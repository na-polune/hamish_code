#!/bin/bash
#
# Builds HAMISH in a scratch copy and checks short simulations against stored
# references. Source files and run directories in the checkout are not changed.
#
# Usage:
#   tests/run_tests.sh            run every check
#   tests/run_tests.sh --update   replace the references with the new results
#
# The script takes about 100 seconds and gives up after 150 seconds.
#
set -euo pipefail

if [ -z "${HAMISH_TESTS_TIMED:-}" ]; then
  limit=${HAMISH_TESTS_LIMIT:-150}
  HAMISH_TESTS_TIMED=yes timeout -k 10 "$limit" "$0" "$@" &
  timer=$!
  trap 'kill $timer 2> /dev/null; exit 130' INT TERM
  status=0
  wait $timer || status=$?
  if [ $status -eq 124 ] || [ $status -eq 137 ]; then
    echo "FAIL  gave up after $limit seconds"
  fi
  exit $status
fi

cd "$(dirname "$0")/.."
root=$PWD
work=$root/tests/build
copy=$work/hamish
check="python3 $root/tests/check_results.py"
cases=casefiles/default
failed=0

update=
case "${1:-}" in
  '') ;;
  --update) update=yes ;;
  *) sed -n '3,11s/^# \{0,1\}//p' "$root/tests/run_tests.sh"; exit 2 ;;
esac

for tool in git make mpifort mpirun python3; do
  command -v "$tool" > /dev/null || { echo "Missing program: $tool"; exit 2; }
done

pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; failed=$((failed + 1)); }

stop() {
  echo "FAIL  $1"
  echo "      Log: $2"
  grep -n -m 5 -E 'Error|No such file|cannot find' "$2" | sed 's/^/      /' || true
  echo "Stopped: the remaining checks need a working build."
  exit 1
}

# run_case DIRECTORY PROCESSES [THREADS]
# Expects cont.dat, chem.dat and any restart file in DIRECTORY.
run_case() {
  cp "$copy/run/sten.dat" "$work/$1/"
  if (cd "$work/$1" && ulimit -S -s unlimited &&
      OMP_NUM_THREADS=${3:-1} mpirun --bind-to none -n "$2" \
        "$copy/src/hamish" > hamish.log 2>&1) &&
      grep -q 'normal termination of program' "$work/$1/rept.res"; then
    pass "$1: run completed"
  else
    fail "$1: run did not complete (see tests/build/$1/hamish.log)"
    return 1
  fi
}

# verify DESCRIPTION ARGUMENTS...
verify() {
  local name=$1
  shift
  if $check "$@"; then pass "$name"; else fail "$name"; fi
}

# extract CASE DIRECTORY
# Writes a table, and a plot if Matplotlib is installed, to tests/build/results.
extract() {
  local out=$work/results/$1
  if python3 "$root/utils/extract_results.py" "$work/$2" --csv "$out.csv" \
      ${plots:+--plot "$out.png"} > "$out.txt" 2>&1; then
    pass "$1: results extracted"
  else
    fail "$1: results not extracted (see tests/build/results/$1.txt)"
  fi
}

# compare_reference CASE DIRECTORY
compare_reference() {
  if [ -n "$update" ]; then
    $check reference "$work/$2" "$1" --update
    echo "NEW   $1: reference replaced"
  else
    verify "$1: matches the reference" reference "$work/$2" "$1"
  fi
}

# ---------------------------------------------------------------------------
# Build in a copy without ignored files, so that no old program, module or
# library can hide a problem.

rm -rf "$work"
mkdir -p "$copy" "$work/results"
plots=
if python3 -c "import matplotlib" 2> /dev/null; then plots=yes; fi
git ls-files -z --cached --others --exclude-standard |
  while IFS= read -r -d '' file; do
    if [ -e "$file" ] || [ -L "$file" ]; then printf '%s\0' "$file"; fi
  done | tar --null -T - -cf - | tar -xf - -C "$copy"

cd "$copy"
log=$work/build.log
# These array sizes and this initial condition serve every case below.
cp src/case_sizes_options/case_sizes_25step.F90 src/case_sizes.F90
cp src/flamin_options/flamin_tgv.F90 src/flamin.F90
(cd src && ./Allmake) > "$log" 2>&1 || true
for program in hamish hamorf stoich toview \
               ppchem/pp{thrm,chem,hfit,diff,dfit,radn,chkn,duck}; do
  [ -x "src/$program" ] || stop "build: $program was not created" "$log"
done
pass "build: solver, pre-processors and tools"

# ---------------------------------------------------------------------------
# One-dimensional methane-air flame: 25-step chemistry, mixture-averaged
# transport and radiation on a fixed mesh.

name=flame_1d
mkdir "$work/$name"
cp "$root/tests/cases/$name/cont.dat" "$work/$name/"
cp $cases/25step_mavt/chem_25step.dat "$work/$name/chem.dat"
cp $cases/25step_mavt/diff_25step.dat "$work/$name/diff.dat"
cp $cases/25step_mavt/radn_25step.dat "$work/$name/radn.dat"
cp $cases/25step_mavt/dmpi_25step_mavt_soret_dufour_radn.dat \
   "$work/$name/dmpi0000000.dat"
if run_case $name 1; then
  compare_reference $name $name
  extract $name $name
fi

# ---------------------------------------------------------------------------
# One-dimensional propagating flame with adaptive mesh refinement.

name=adaptive_flame_1d
mkdir "$work/$name"
cp $cases/1step/cont_1step_propag_adapt.dat "$work/$name/cont.dat"
cp $cases/1step/chem_1step.dat "$work/$name/chem.dat"
cp $cases/1step/dmpi0000000_1step_propag_adapt.dat "$work/$name/dmpi0000000.dat"
cp -r "$work/$name" "$work/${name}_threads2"
if run_case $name 1; then
  compare_reference $name $name
  extract $name $name
  if run_case ${name}_threads2 1 2; then
    verify "$name: one and two threads agree" \
      same "$work/$name" "$work/${name}_threads2"
  fi
fi

# ---------------------------------------------------------------------------
# Three-dimensional Taylor-Green vortex in a periodic box, on one process, on
# two, and on one with two threads.

name=taylor_green_3d
completed=0
for processes in 1 2; do
  directory=${name}_np$processes
  mkdir "$work/$directory"
  cp "$root/tests/cases/$name/cont.dat" "$work/$directory/"
  cp $cases/1step/chem_1step.dat "$work/$directory/chem.dat"
  if run_case $directory $processes; then
    completed=$((completed + 1))
  fi
done
if [ $completed -eq 2 ]; then
  compare_reference $name ${name}_np1
  extract $name ${name}_np1
  verify "$name: mass and energy are conserved" conserved "$work/${name}_np1"
  verify "$name: one and two processes agree" \
    same "$work/${name}_np1" "$work/${name}_np2"
  directory=${name}_threads2
  mkdir "$work/$directory"
  cp "$root/tests/cases/$name/cont.dat" "$work/$directory/"
  cp $cases/1step/chem_1step.dat "$work/$directory/chem.dat"
  if run_case $directory 1 2; then
    verify "$name: one and two threads agree" \
      same "$work/${name}_np1" "$work/$directory"
  fi
fi

# ---------------------------------------------------------------------------

echo "Results: tests/build/results"
if [ $failed -gt 0 ]; then
  echo "$failed check(s) failed."
  exit 1
fi
if [ -n "$update" ]; then
  echo "References replaced. Review the differences before committing them."
else
  echo "All checks passed."
fi
