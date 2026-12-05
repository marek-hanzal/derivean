#pragma once

#include "Arguments.hpp"
#include "geometry/type/Vec3.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::forensic {

inline constexpr double kDegToRad = std::numbers::pi / 180.0;
inline constexpr double kRadToDeg = 180.0 / std::numbers::pi;

inline geometry::Vec3 latLonToUnit(double latDeg, double lonDeg) noexcept {
    const double lat = latDeg * kDegToRad, lon = lonDeg * kDegToRad, cl = std::cos(lat);
    return {cl * std::cos(lon), cl * std::sin(lon), std::sin(lat)};
}

inline void unitToLatLon(geometry::Vec3 u, double& latDeg, double& lonDeg) noexcept {
    const double r = geometry::length(u);
    if (r <= 1e-12) { latDeg = 0.0; lonDeg = 0.0; return; }
    const geometry::Vec3 n = u * (1.0 / r);
    latDeg = std::asin(std::clamp(n.z, -1.0, 1.0)) * kRadToDeg;
    lonDeg = std::atan2(n.y, n.x) * kRadToDeg;
}

inline bool parseStrictDouble(const std::string& s, double& out) noexcept {
    if (s.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) return false;
    out = v;
    return true;
}

inline bool parseOptionalDouble(const Arguments& args, const std::string& key, double fallback,
                                double& out, std::string& errOut) {
    if (!args.has(key)) { out = fallback; return true; }
    if (!parseStrictDouble(args.text(key, ""), out)) {
        errOut = "invalid numeric value for --" + key + ": '" + args.text(key, "") + "'";
        return false;
    }
    return true;
}

inline bool parseLatLon(const Arguments& args, double& latDeg, double& lonDeg) {
    const std::string at = args.text("at", "");
    if (!at.empty()) {
        const size_t comma = at.find(',');
        if (comma == std::string::npos || at.find(',', comma + 1) != std::string::npos) return false;
        if (!parseStrictDouble(at.substr(0, comma), latDeg) || !parseStrictDouble(at.substr(comma + 1), lonDeg)) return false;
        return latDeg >= -90.0 && latDeg <= 90.0 && lonDeg >= -360.0 && lonDeg <= 360.0;
    }
    if (args.has("lat") && !parseStrictDouble(args.text("lat", ""), latDeg)) return false;
    else if (!args.has("lat")) latDeg = 0.0;
    if (args.has("lon") && !parseStrictDouble(args.text("lon", ""), lonDeg)) return false;
    else if (!args.has("lon")) lonDeg = 0.0;
    return latDeg >= -90.0 && latDeg <= 90.0 && lonDeg >= -360.0 && lonDeg <= 360.0;
}

inline std::vector<std::string> parseCsvList(const std::string& csv) {
    std::vector<std::string> out;
    size_t pos = 0;
    while (pos < csv.size()) {
        size_t end = csv.find(',', pos);
        if (end == std::string::npos) end = csv.size();
        std::string tok = csv.substr(pos, end - pos);
        while (!tok.empty() && tok.front() == ' ') tok.erase(tok.begin());
        while (!tok.empty() && tok.back() == ' ') tok.pop_back();
        if (!tok.empty()) out.push_back(std::move(tok));
        pos = end + 1;
    }
    return out;
}

} // namespace derivean::forensic
