#pragma once

#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <set>
#include <string>

// Parses `--name value` pairs and boolean `--flag` switches after the subcommand word.
struct Arguments {
    std::map<std::string, std::string> values;
    std::set<std::string> flags;

    Arguments(int count, char** words) {
        for (int i = 2; i < count; ++i) {
            const std::string arg = words[i];
            if (arg.rfind("--", 0) != 0) continue;
            const std::string name = arg.substr(2);
            if (i + 1 < count) {
                const std::string next = words[i + 1];
                const bool nextIsOption = next.rfind("--", 0) == 0 && next.size() > 2 && !std::isdigit(static_cast<unsigned char>(next[2]));
                if (!nextIsOption) {
                    values[name] = next;
                    flags.insert(name);
                    ++i;
                    continue;
                }
            }
            flags.insert(name);
        }
    }

    bool has(const std::string& name) const {
        return flags.contains(name) || values.contains(name);
    }

    double number(const std::string& name, double fallback) const {
        const auto found = values.find(name);
        return found == values.end() ? fallback : std::strtod(found->second.c_str(), nullptr);
    }

    uint64_t seed() const {
        const auto found = values.find("seed");
        return found == values.end() ? 42 : std::strtoull(found->second.c_str(), nullptr, 10);
    }

    std::string text(const std::string& name, const std::string& fallback) const {
        const auto found = values.find(name);
        return found == values.end() ? fallback : found->second;
    }
};

int approxCommand(const Arguments& arguments);
int approxCheckCommand(const Arguments& arguments);
int sphereAuditCommand(const Arguments& arguments);
int initialAuditCommand(const Arguments& arguments);
int probeCommand(const Arguments& arguments);
int traceCommand(const Arguments& arguments);
