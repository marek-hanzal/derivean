#!/bin/sh
# After mise run test-engine on macOS arm64, retain symbols for just this check.
set -eu
build=./@app/build
objects="$build/.objs/derivean-engine-tests/macosx/arm64/release/__/@engine/test/seeded-replay"
program=.out/engine/seeded-replay
xcrun clang++ -std=c++23 -I@engine/test -x c++ - -x none \
    "$objects"/Continuation.cpp.o "$objects"/Evolution.cpp.o \
    -L"$build"/macosx/arm64/release -lderivean-engine -lderivean-simulation -lderivean-world \
    -o "$program" <<'CPP'
#include "seeded-replay/Continuation.hpp"
int main() { derivean::engine::test::checkSeededContinuation(); }
CPP

# Count the sole Philox caller on all threads. After both continuations, skip the
# replacement solve and stop at the serial reference before it regenerates the same exchange.
counts='script print("counts", *[lldb.target.FindBreakpointByID(number).GetHitCount() for number in (1, 2)])'
xcrun lldb --no-lldbinit --batch "$program" \
    -o 'breakpoint set --name chooseCenters --auto-continue true' \
    -o 'breakpoint set --name enterDayTime --auto-continue true' \
    -o 'breakpoint set --name compareEvolution' \
    -o run -o "$counts" -o 'thread step-out' -o "$counts" \
    -o 'breakpoint set --name derivean::simulation::initialEquilibrium::solve --ignore-count 1' \
    -o continue -o "$counts" -o continue -o "$counts" \
    -o 'script print("exit", lldb.process.GetExitStatus())' > "$program.log"

expected='counts 1 0
counts 1 2
counts 2 2
counts 3 2
exit 0'
actual=$(grep -E '^(counts|exit) ' "$program.log")
if [ "$actual" != "$expected" ]; then
    printf 'Unexpected generator and Day Time counts in %s.log\nObserved\n%s\nExpected\n%s\n' \
        "$program" "$actual" "$expected" >&2
    exit 1
fi
printf 'S08 | generator calls during both continuations 0, Day Time entries 2\n'
