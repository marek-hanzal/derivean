#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <string_view>

namespace derivean::engine::surfaceInspection {
namespace {

[[nodiscard]] constexpr bool isStructuralBaseMesoOperator(
    std::string_view operatorName, stringIdentifier::StringIdentifier operatorIdentifier) noexcept {
    if (operatorIdentifier == stringIdentifier::makeCompileTimeStringIdentifier("tectonicUplift")) {
        return operatorName == "tectonicUplift";
    }
    if (operatorIdentifier == stringIdentifier::makeCompileTimeStringIdentifier("bedrockStratigraphy")) {
        return operatorName == "bedrockStratigraphy";
    }
    return false;
}

[[nodiscard]] std::string_view displayOperatorToken(std::string_view operatorName,
                                                    stringIdentifier::StringIdentifier operatorIdentifier) noexcept {
    switch (operatorIdentifier.value) {
    case stringIdentifier::makeCompileTimeStringIdentifier("hydraulicErosion").value:
        return operatorName == "hydraulicErosion" ? "Hyd" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("thermalTalus").value:
        return operatorName == "thermalTalus" ? "Tal" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("glacialTrough").value:
        return operatorName == "glacialTrough" ? "Glc" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("aeolianTransport").value:
        return operatorName == "aeolianTransport" ? "Aeo" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("coastalAbrasion").value:
        return operatorName == "coastalAbrasion" ? "Cst" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("effusiveFlow").value:
        return operatorName == "effusiveFlow" ? "Eff" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("karstDissolution").value:
        return operatorName == "karstDissolution" ? "Krs" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("massWasting").value:
        return operatorName == "massWasting" ? "Lnd" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("freezeThawExfoliation").value:
        return operatorName == "freezeThawExfoliation" ? "Exf" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("tectonicUplift").value:
        return operatorName == "tectonicUplift" ? "Tec" : operatorName;
    case stringIdentifier::makeCompileTimeStringIdentifier("bedrockStratigraphy").value:
        return operatorName == "bedrockStratigraphy" ? "Str" : operatorName;
    default:
        return operatorName;
    }
}

} // namespace

namespace detail {

double cleanInspectionDisplayZero(double value, double epsilon) noexcept {
    if (!std::isfinite(value) || std::abs(value) < epsilon) {
        return 0.0;
    }
    return value;
}

std::string formatInspectionCompactDistance(double meters) {
    if (std::abs(meters) >= 1'000.0) {
        return std::format("{:.2f} km", meters * 1.0e-3);
    }
    return std::format("{:.1f} m", meters);
}

std::string formatInspectionSignedMeters(double meters) {
    return std::format("{:+.1f} m", cleanInspectionDisplayZero(meters, 0.05));
}

std::string formatInspectionCoordinateLatitude(double degrees) {
    return std::format("{:.3f}°{}", std::abs(degrees), degrees >= 0.0 ? "N" : "S");
}

std::string formatInspectionCoordinateLongitude(double degrees) {
    return std::format("{:.3f}°{}", std::abs(degrees), degrees >= 0.0 ? "E" : "W");
}

std::string_view inspectionCompassCardinal(double degrees) noexcept {
    static constexpr std::array<std::string_view, 8U> cardinals{"N", "NE", "E", "SE", "S", "SW", "W", "NW"};
    const double wrapped = std::fmod(std::fmod(degrees, 360.0) + 360.0, 360.0);
    const auto index = static_cast<std::size_t>(std::lround(wrapped / 45.0)) % 8U;
    return cardinals[index];
}

std::string summarizeActiveMesoOperatorsCompact(const LiveMesoInspectionSample& liveMeso) {
    if (liveMeso.activeOperators.empty()) {
        return "none";
    }
    std::string summary;
    std::size_t shownCount = 0U;
    std::size_t sculptingTotalCount = 0U;
    for (const MesoOperatorInspection& entry : liveMeso.activeOperators) {
        const stringIdentifier::StringIdentifier operatorIdentifier =
            stringIdentifier::hashStringIdentifier(entry.operatorName);
        if (isStructuralBaseMesoOperator(entry.operatorName, operatorIdentifier)) {
            continue;
        }
        ++sculptingTotalCount;
        if (shownCount < 4U) {
            if (!summary.empty()) {
                summary += ' ';
            }
            summary += std::format("{}{:.2f}({})", displayOperatorToken(entry.operatorName, operatorIdentifier),
                                   entry.weight, entry.iterationCount);
            ++shownCount;
        }
    }
    if (sculptingTotalCount > shownCount) {
        summary += std::format(" +{}", sculptingTotalCount - shownCount);
    }
    if (summary.empty()) {
        for (const MesoOperatorInspection& entry : liveMeso.activeOperators) {
            if (!summary.empty()) {
                summary += ' ';
            }
            const stringIdentifier::StringIdentifier operatorIdentifier =
                stringIdentifier::hashStringIdentifier(entry.operatorName);
            summary +=
                std::format("{}{:.2f}", displayOperatorToken(entry.operatorName, operatorIdentifier), entry.weight);
        }
    }
    return summary;
}

std::string summarizeAnchorMechanismCompact(const SurfaceInspectionAnchorSlot& anchor) {
    const std::string_view fullName = anchor.mechanismName;
    if (fullName.empty() || fullName == "None") {
        return "None";
    }
    std::size_t plusCount = 0U;
    for (const char character : fullName) {
        if (character == '+') {
            ++plusCount;
        }
    }
    const std::size_t firstPlus = fullName.find('+');
    const std::string_view primaryName =
        firstPlus == std::string_view::npos ? fullName : fullName.substr(0U, firstPlus);
    return plusCount > 0U ? std::format("{}(+{})", primaryName, plusCount) : std::string(primaryName);
}

std::string summarizeArchetypeBlendCompact(const SurfaceInspectionGeology& geology) {
    if (geology.archetypeWeights.empty()) {
        return "Fallback 1.00";
    }
    std::string summary;
    const std::size_t count = std::min<std::size_t>(geology.archetypeWeights.size(), 2U);
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& entry = geology.archetypeWeights[index];
        if (!summary.empty()) {
            summary += " + ";
        }
        summary += std::format("{} {:.0f}%", terrainArchetypes::archetypeIdentifierStableKey(entry.identifier),
                               entry.weight * 100.0);
    }
    return summary;
}

} // namespace detail

std::string formatSurfacePointInspectionClipboardSummary(const SurfacePointInspectionReport& report) {
    if (!report.hit) {
        return std::format("[DeRivean Surface Inspector] MISS (sky/horizon) | seed={} cam=({:.4f},{:.4f}) alt={:.1f}m",
                           report.worldSeed, report.camera.latitudeDegrees, report.camera.longitudeDegrees,
                           report.camera.altitudeMeters);
    }
    const auto& primaryMaterial = lookupSurfaceMatterClassDescriptor(report.material.primaryMaterialRowIndex);
    return std::format(
        "[DeRivean Surface Inspector]\n"
        "Location: {} {} | Alt {:+.1f} m | Dist {} | {} | HitSrc {} | Slope {:.1f}° {}\n"
        "Meso/Arch: Col #{} | Tile ({},{}) [{}] dZ {:+.1f} m | Recipe {} | Ops: {}\n"
        "Archetype: {} | AnchorSlot: {} ({} {:.1f}m str={:.2f} rest={:.2f} BandA={})\n"
        "Material: #{} {} ({:.0f}%) | R={:.2f} M={:.2f} T={:.1f}K P={:.3f}bar Wet={:.2f} Water={:.2f}m\n"
        "Isolate: --specimen {} {} | sandbox={} | {}",
        detail::formatInspectionCoordinateLatitude(report.location.latitudeDegrees),
        detail::formatInspectionCoordinateLongitude(report.location.longitudeDegrees), report.location.altitudeMeters,
        detail::formatInspectionCompactDistance(report.location.hitDistanceMeters),
        surfaceMeshLevelOfDetailBandLabel(report.location.meshLevelOfDetailBand),
        surfaceInspectionHitSourceKey(report.location.hitSource), report.location.slopeDegrees,
        detail::inspectionCompassCardinal(report.location.aspectDegrees), report.geology.columnIndex,
        report.geology.liveMeso.tileEastIndex, report.geology.liveMeso.tileSouthIndex,
        mesoTileInspectionStatusKey(report.geology.liveMeso.status), report.geology.liveMeso.elevationDeltaMeters,
        report.isolation.mesoRecipeName, detail::summarizeActiveMesoOperatorsCompact(report.geology.liveMeso),
        detail::summarizeArchetypeBlendCompact(report.geology), report.geology.anchorSlot.mechanismName,
        surfaceAnchorScaleBandLabel(report.geology.anchorSlot.scaleBand), report.geology.anchorSlot.scaleMeters,
        report.geology.anchorSlot.slotStrength, report.geology.anchorSlot.naturalRestFactor,
        report.geology.anchorSlot.bandAOverhangActive ? "ON" : "OFF",
        static_cast<unsigned>(report.material.primaryMaterialRowIndex), primaryMaterial.displayName,
        report.material.primaryBlendWeight * 100.0, report.material.roughness, report.material.metallic,
        report.material.temperatureKelvin, report.material.pressureBar, report.material.wetness,
        report.material.waterDepthMeters, report.isolation.catalogSpecimenIdentifier,
        report.isolation.catalogMatterClassArgument, report.isolation.sandboxSceneIdentifier,
        report.isolation.reproduction);
}

} // namespace derivean::engine::surfaceInspection
