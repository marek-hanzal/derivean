#include "Arguments.hpp"

#include <cstdio>
#include <string>

int main(int count, char** words) {
    const std::string command = count > 1 ? words[1] : "";
    const Arguments arguments(count, words);
    if (command == "sphere-audit") return sphereAuditCommand(arguments);
    if (command == "initial-audit") return initialAuditCommand(arguments);
    if (command == "probe") return probeCommand(arguments);
    if (command == "trace") return traceCommand(arguments);
    if (command == "approx") return approxCommand(arguments);
    if (command == "approx-check") return approxCheckCommand(arguments);
    std::fprintf(stderr, "usage: terra <sphere-audit|initial-audit|probe|trace|approx|approx-check> [--option value]\n");
    return 2;
}
