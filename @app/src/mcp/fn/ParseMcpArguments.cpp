#include "mcp/fn/ParseMcpArguments.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <nlohmann/json.hpp>
#include <optional>
#include <utility>

namespace derivean::application {
namespace {
using nlohmann::json;

template <typename Integer> std::optional<Integer> decimalInteger(const json& value) {
    const auto& digits = value.get_ref<const std::string&>();
    if ((digits.size() > 1 && digits.front() == '0') || digits.starts_with("-0")) {
        return {};
    }
    Integer parsed{};
    const auto* end = digits.data() + digits.size();
    const auto result = std::from_chars(digits.data(), end, parsed);
    if (result.ec == std::errc{} && result.ptr == end) {
        return parsed;
    }
    return {};
}

bool normalizeInteger(const json& range, json& value) {
    const bool signedRange = range.at("minimum") < 0;
    if (value.is_string()) {
        if (signedRange) {
            if (const auto parsed = decimalInteger<std::int64_t>(value)) {
                value = *parsed;
                return true;
            }
        } else if (const auto parsed = decimalInteger<std::uint64_t>(value)) {
            value = *parsed;
            return true;
        }
        return false;
    }
    if (value.is_number_unsigned()) {
        return value.get<std::uint64_t>() <= range.at("maximum").get<std::uint64_t>();
    }
    return signedRange && value.is_number_integer() &&
           value.get<std::int64_t>() >= range.at("minimum").get<std::int64_t>();
}

bool finiteNumber(const json& input) {
    return input.is_number() && std::isfinite(input.get<double>());
}

// Only the shapes declared by the native tools are permitted. Normalize
// decimal integer strings before any game command can observe the arguments.
bool normalize(const json& property, json& value) {
    if (property.contains("oneOf")) {
        const auto& branches = property.at("oneOf");
        if (branches.size() == 2U && branches.at(0).contains("pattern") && branches.at(1).contains("maximum")) {
            return normalizeInteger(branches.at(1), value);
        }
        for (const auto& branch : branches) {
            json candidate = value;
            if (normalize(branch, candidate)) {
                value = std::move(candidate);
                return true;
            }
        }
        return false;
    }
    const auto& type = property.at("type");
    if (type == "object") {
        if (!value.is_object()) {
            return false;
        }
        auto normalized = parseMcpArguments(std::move(value), property);
        if (!normalized) {
            return false;
        }
        value = std::move(*normalized);
        return true;
    }
    if (type == "array") {
        return value.is_array() && value.size() == property.at("minItems") &&
               std::ranges::all_of(value, [&](json& item) {
                   return normalize(property.at("items"), item);
               });
    }
    if (type == "number") {
        if (!finiteNumber(value)) {
            return false;
        }
        const auto numeric = value.get<double>();
        return (!property.contains("minimum") || numeric >= property.at("minimum").get<double>()) &&
               (!property.contains("maximum") || numeric <= property.at("maximum").get<double>()) &&
               (!property.contains("exclusiveMinimum") || numeric > property.at("exclusiveMinimum").get<double>());
    }
    if (type == "boolean") {
        return value.is_boolean();
    }
    if (type == "string" && !property.contains("enum")) {
        return value.is_string();
    }
    if (type == "integer" && !property.contains("enum")) {
        if (value.is_number_unsigned()) {
            const auto numeric = value.get<std::uint64_t>();
            const bool aboveMinimum = !property.contains("minimum") ||
                                      property.at("minimum").get<std::int64_t>() <= 0 ||
                                      numeric >= static_cast<std::uint64_t>(property.at("minimum").get<std::int64_t>());
            const bool belowMaximum =
                !property.contains("maximum") ||
                (property.at("maximum").get<std::int64_t>() >= 0 &&
                 numeric <= static_cast<std::uint64_t>(property.at("maximum").get<std::int64_t>()));
            return aboveMinimum && belowMaximum;
        }
        if (!value.is_number_integer()) {
            return false;
        }
        const auto numeric = value.get<std::int64_t>();
        return (!property.contains("minimum") || numeric >= property.at("minimum").get<std::int64_t>()) &&
               (!property.contains("maximum") || numeric <= property.at("maximum").get<std::int64_t>());
    }
    if ((type == "integer" && value.is_number_unsigned()) || (type == "string" && value.is_string())) {
        const auto& allowed = property.at("enum");
        return std::ranges::find(allowed, value) != allowed.end();
    }
    return false;
}
} // namespace

std::expected<nlohmann::json, std::string> parseMcpArguments(nlohmann::json arguments, const nlohmann::json& schema) {
    const auto& properties = schema.at("properties");
    for (auto& [key, value] : arguments.items()) {
        const auto property = properties.find(key);
        if (property == properties.end()) {
            return std::unexpected("Unexpected argument: " + key);
        }
        if (!normalize(*property, value)) {
            return std::unexpected("Invalid " + key + ". Check the type and range in tools/list.");
        }
    }
    if (schema.contains("required")) {
        for (const auto& property : schema.at("required")) {
            const auto& key = property.get_ref<const std::string&>();
            if (!arguments.contains(key)) {
                return std::unexpected("Missing argument: " + key);
            }
        }
    }
    if (schema.contains("minProperties") && arguments.size() < schema.at("minProperties")) {
        return std::unexpected("Provide at least one view property.");
    }
    if (schema.contains("maxProperties") && arguments.size() > schema.at("maxProperties")) {
        return std::unexpected("Choose exactly one view action.");
    }
    if (schema.contains("not")) {
        const auto& pair = schema.at("not").at("required");
        const auto& first = pair.at(0).get_ref<const std::string&>();
        const auto& second = pair.at(1).get_ref<const std::string&>();
        if (arguments.contains(first) && arguments.contains(second)) {
            return std::unexpected("Choose either " + first + " or " + second + ".");
        }
    }
    return arguments;
}
} // namespace derivean::application
