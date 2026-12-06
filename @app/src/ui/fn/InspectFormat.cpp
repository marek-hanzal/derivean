#include "ui/fn/InspectFormat.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <optional>
#include <variant>

namespace derivean::app {
namespace {

const std::variant<double, std::string>* findField(const derivean::Inspection& rec, std::string_view key) {
    for (const auto& [k, v] : rec) {
        if (k == key) return &v;
    }
    return nullptr;
}

std::optional<double> findNum(const derivean::Inspection& rec, std::string_view key) {
    const auto* v = findField(rec, key);
    if (!v) return std::nullopt;
    if (const auto* d = std::get_if<double>(v)) return *d;
    return std::nullopt;
}

std::string findStr(const derivean::Inspection& rec, std::string_view key, const char* fallback = "-") {
    const auto* v = findField(rec, key);
    if (!v) return fallback;
    if (const auto* s = std::get_if<std::string>(v)) return escapeRml(*s);
    return fallback;
}

} // namespace

std::string formatEpochLabel(double ageYears) {
    char buf[48];
    const double clamped = std::isfinite(ageYears) ? std::max(0.0, ageYears) : 4.6e9;
    if (clamped >= 1.0e9) {
        std::snprintf(buf, sizeof(buf), "%.2f Gyr", clamped * 1e-9);
    } else if (clamped >= 100.0e6) {
        std::snprintf(buf, sizeof(buf), "%.0f Myr", clamped * 1e-6);
    } else if (clamped >= 1.0e6) {
        std::snprintf(buf, sizeof(buf), "%.1f Myr", clamped * 1e-6);
    } else if (clamped >= 1.0e3) {
        std::snprintf(buf, sizeof(buf), "%.0f kyr", clamped * 1e-3);
    } else {
        std::snprintf(buf, sizeof(buf), "%.0f yr", clamped);
    }
    return buf;
}

std::string escapeRml(std::string_view text) {
    std::string out;
    out.reserve(text.size() + 8);
    for (char ch : text) {
        if (ch == '&') out += "&amp;";
        else if (ch == '<') out += "&lt;";
        else if (ch == '>') out += "&gt;";
        else out.push_back(ch);
    }
    return out;
}

std::string formatInspectionRml(const derivean::Inspection& record) {
    if (record.empty()) return "No site data.";
    const double lat = findNum(record, "latitude °").value_or(0.0);
    const double lon = findNum(record, "longitude °").value_or(0.0);
    const double ground = findNum(record, "ground").value_or(0.0);
    const double rock = findNum(record, "rock").value_or(0.0);
    const double sea = findNum(record, "seaLevel").value_or(0.0);
    const bool hasSea = sea > -50'000.0;
    const double digFloor = findNum(record, "digFloor m").value_or(0.0);
    const double geotherm = findNum(record, "geotherm °C/km").value_or(0.0);
    const double plateSpd = findNum(record, "Tectonic speed cm/yr").value_or(0.0);
    const double mantleK = findNum(record, "Mantle anomaly K").value_or(0.0);
    const double magma = findNum(record, "Magma fraction").value_or(0.0);
    const auto primordial = findNum(record, "Primordial melt silica wt%");
    const auto lavaM = findNum(record, "Volcanic / Solidified lava m");
    const auto pyroclasts = findNum(record, "Volcanic / Dense deposits m");
    const auto altered = findNum(record, "Volcanic / Altered substrate m");
    const auto depositSilica = findNum(record, "Volcanic / Deposit silica wt%");
    const double dayH = findNum(record, "Day length h").value_or(24.0);

    const double airC = findNum(record, "Weather / Air temperature °C").value_or(0.0);
    const double pressHpa = findNum(record, "Weather / Pressure Pa").value_or(101325.0) * 0.01;
    const double rhPct = findNum(record, "Weather / Relative humidity").value_or(0.0) * 100.0;
    const double rain = findNum(record, "Weather / Rain mm/h").value_or(0.0);
    const double snow = findNum(record, "Weather / Snow mm/h").value_or(0.0);
    const double wE = findNum(record, "Weather / Wind east m/s").value_or(0.0);
    const double wS = findNum(record, "Weather / Wind south m/s").value_or(0.0);
    const double cloudPct = findNum(record, "Weather / Cloud cover").value_or(0.0) * 100.0;

    const double ocCur = findNum(record, "Ocean / Current speed m/s").value_or(0.0);
    const double ocSst = findNum(record, "Ocean / Sea surface temp °C").value_or(0.0);
    const double ocUpw = findNum(record, "Ocean / Upwelling m/day").value_or(0.0);
    const double ocSal = findNum(record, "Ocean / Salinity kg/m³").value_or(0.0);
    const double ocIce = findNum(record, "Ocean / Sea ice fraction").value_or(0.0) * 100.0;
    const double freshIcePct = findNum(record, "Hydrology / Freshwater ice cover").value_or(0.0) * 100.0;
    const double freshIceM = findNum(record, "Hydrology / Freshwater ice m").value_or(0.0);

    const int nQuakes = int(std::lround(findNum(record, "Seismic / Active quakes").value_or(0.0)));
    const double nearQuakeKm = findNum(record, "Seismic / Nearest quake km").value_or(1e9);
    const double nearQuakeMw = findNum(record, "Seismic / Nearest quake Mw").value_or(0.0);
    const int nErupt = int(std::lround(findNum(record, "Volcanic / Active eruptions").value_or(0.0)));
    const double nearEruptKm = findNum(record, "Volcanic / Nearest eruption km").value_or(1e9);
    const double nearEruptVei = findNum(record, "Volcanic / Nearest eruption VEI").value_or(0.0);
    const int nCraters = int(std::lround(findNum(record, "Impacts / Preserved craters").value_or(0.0)));
    const double nearCraterKm = findNum(record, "Impacts / Nearest crater km").value_or(1e9);
    const double nearCraterDiamKm = findNum(record, "Impacts / Nearest crater diam km").value_or(0.0);
    const double nearCraterAgeMyr = findNum(record, "Impacts / Nearest crater age Myr").value_or(0.0);
    const double nearCraterAngle = findNum(record, "Impacts / Nearest crater angle deg").value_or(45.0);
    const double nearCraterEll = findNum(record, "Impacts / Nearest crater ellipticity").value_or(1.0);
    const bool insideCrater = findNum(record, "Impacts / Inside crater").value_or(0.0) > 0.5;

    const double solar = findNum(record, "Solar irradiance W/m²").value_or(0.0);
    const double grav = findNum(record, "Gravity m/s²").value_or(9.81);

    const std::string surf = findStr(record, "surface");
    const std::string base = findStr(record, "bedrock");
    const std::string regime = findStr(record, "Tectonic regime");

    char geoBuf[160];
    if (nQuakes > 0 && nErupt > 0) {
        std::snprintf(geoBuf, sizeof(geoBuf), "Quakes: %d (M%.1f @ %.0f km) · Volc: %d (VEI %.0f @ %.0f km)",
                      nQuakes, nearQuakeMw, nearQuakeKm, nErupt, nearEruptVei, nearEruptKm);
    } else if (nQuakes > 0) {
        std::snprintf(geoBuf, sizeof(geoBuf), "Quakes: %d (M%.1f @ %.0f km) · Volc: calm",
                      nQuakes, nearQuakeMw, nearQuakeKm);
    } else if (nErupt > 0) {
        std::snprintf(geoBuf, sizeof(geoBuf), "Quakes: calm · Volc: %d (VEI %.0f @ %.0f km)",
                      nErupt, nearEruptVei, nearEruptKm);
    } else {
        std::snprintf(geoBuf, sizeof(geoBuf), "Seismic: calm · Volcanic: calm");
    }

    char craterBuf[160];
    if (nCraters > 0 && nearCraterKm < 1e8) {
        if (insideCrater) {
            if (nearCraterEll > 1.05) {
                std::snprintf(craterBuf, sizeof(craterBuf), "Crater: INSIDE D%.1f km oblique %.0f° a/b=%.1f (%.0f Myr · %d)<br/>",
                              nearCraterDiamKm, nearCraterAngle, nearCraterEll, nearCraterAgeMyr, nCraters);
            } else {
                std::snprintf(craterBuf, sizeof(craterBuf), "Crater: INSIDE D%.1f km (%.0f Myr · %d on planet)<br/>",
                              nearCraterDiamKm, nearCraterAgeMyr, nCraters);
            }
        } else {
            std::snprintf(craterBuf, sizeof(craterBuf), "Craters: %d · nearest D%.1f km @ %.0f km<br/>",
                          nCraters, nearCraterDiamKm, nearCraterKm);
        }
    } else {
        craterBuf[0] = '\0';
    }

    char iceBuf[96];
    if (freshIceM > 0.005) {
        std::snprintf(iceBuf, sizeof(iceBuf), "Freshwater ice: %.0f%% (%.2f m)<br/>", freshIcePct, freshIceM);
    } else {
        iceBuf[0] = '\0';
    }

    char meltBuf[64]{};
    if (primordial) std::snprintf(meltBuf, sizeof(meltBuf), "Primordial melt %.1f wt%% SiO₂<br/>", *primordial);
    char depositBuf[140]{}, silicaBuf[48]{};
    if (lavaM || pyroclasts || altered) {
        std::snprintf(depositBuf, sizeof(depositBuf), "Solid lava %.2f m · Pyroclasts %.2f m<br/>Altered substrate %.2f m<br/>",
                      lavaM.value_or(0.0), pyroclasts.value_or(0.0), altered.value_or(0.0));
    }
    if (depositSilica) std::snprintf(silicaBuf, sizeof(silicaBuf), "Lava deposit %.1f wt%% SiO₂<br/>", *depositSilica);
    char buf[2304];
    std::snprintf(buf, sizeof(buf),
                  "<span class=\"insp-sec\">TERRAIN &amp; LITHOLOGY</span><br/>"
                  "Pos: %.3f°%c %.3f°%c<br/>"
                  "Ground: %+.1f %s (cover %.1f m)<br/>"
                  "Surface: %s · Base: %s<br/>"
                  "%s%s"
                  "Dig floor: %.0f m · Geotherm: %.1f°C/km<br/>"
                  "<span class=\"insp-sec\">TECTONICS &amp; PLANET</span><br/>"
                  "Regime: %s (%.1f cm/yr)<br/>"
                  "Mantle dT: %+.0f K · Magma: %.0f%%<br/>"
                  "%s%s<br/>%s"
                  "Day: %.2f h · Gravity: %.2f m/s²<br/>"
                  "<span class=\"insp-sec\">OCEAN CIRCULATION</span><br/>"
                  "Current: %.2f m/s · SST: %.1f°C · Ice: %.0f%%<br/>"
                  "Upwelling: %+.2f m/d · Salt: %.1f kg/m³<br/>%s"
                  "<span class=\"insp-sec\">ATMOSPHERE &amp; SKY</span><br/>"
                  "Air: %.1f°C · %.0f hPa · RH %.0f%%<br/>"
                  "Wind: %.1f m/s · Cloud: %.0f%%<br/>"
                  "Rain: %.1f · Snow: %.1f mm/h · Sun: %.0f W/m²",
                  std::abs(lat), lat >= 0.0 ? 'N' : 'S',
                  std::abs(lon), lon >= 0.0 ? 'E' : 'W',
                  (hasSea ? ground - sea : ground), hasSea ? "m ASL" : "m above datum", std::max(0.0, ground - rock),
                  surf.c_str(), base.c_str(),
                  depositBuf, silicaBuf,
                  digFloor, geotherm,
                  regime.c_str(), plateSpd,
                  mantleK, magma * 100.0, meltBuf, geoBuf, craterBuf,
                  dayH, grav,
                  ocCur, ocSst, ocIce,
                  ocUpw, ocSal, iceBuf,
                  airC, pressHpa, rhPct,
                  std::hypot(wE, wS), cloudPct,
                  rain, snow, solar);
    return buf;
}

std::string formatDiagnosticLocator(uint64_t seed, double ageYears, double latDeg, double lonDeg,
                                    std::string_view checkpointPath) {
    const double safeAge = std::isfinite(ageYears) ? std::max(0.0, ageYears) : 0.0;
    const double safeLat = std::isfinite(latDeg) ? std::clamp(latDeg, -90.0, 90.0) : 0.0;
    const double safeLon = std::isfinite(lonDeg) ? std::clamp(lonDeg, -360.0, 360.0) : 0.0;
    char tail[192];
    if (!checkpointPath.empty()) {
        std::string escaped;
        escaped.reserve(checkpointPath.size());
        for (char ch : checkpointPath) {
            if (ch == '"' || ch == '\\') escaped.push_back('\\');
            escaped.push_back(ch);
        }
        std::snprintf(tail, sizeof(tail), "\" --age %.17g --at %.8f,%.8f  # seed=%llu",
                      safeAge, safeLat, safeLon, static_cast<unsigned long long>(seed));
        return "terra probe --checkpoint \"" + escaped + tail;
    }
    std::snprintf(tail, sizeof(tail), "terra probe --seed %llu --age %.17g --at %.8f,%.8f",
                  static_cast<unsigned long long>(seed), safeAge, safeLat, safeLon);
    return tail;
}

} // namespace derivean::app
