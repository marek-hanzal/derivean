#pragma once

#include <cstdint>
#include <cstdlib>
#include <map>
#include <string>

// `--name value` pairs after the command word.
struct Arguments {
    std::map<std::string, std::string> values;

    Arguments(int count, char** words) {
        for (int i = 2; i + 1 < count; i += 2) {
            const std::string name = words[i];
            if (name.rfind("--", 0) == 0) values[name.substr(2)] = words[i + 1];
        }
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
