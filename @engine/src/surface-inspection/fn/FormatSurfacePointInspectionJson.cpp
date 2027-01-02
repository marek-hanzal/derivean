#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"

#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <cmath>
#include <format>
#include <string_view>

namespace derivean::engine::surfaceInspection {
namespace {

[[nodiscard]] std::string escapeJsonString(std::string_view text) {
    std::string output;
    output.reserve(text.size() + 4U);
    output.push_back('"');
    for (const char character : text) {
        switch (character) {
        case '"':
            output += "\\\"";
            break;
        case '\\':
            output += "\\\\";
            break;
        case '\n':
            output += "\\n";
            break;
        case '\r':
            output += "\\r";
            break;
        case '\t':
            output += "\\t";
            break;
        default:
            if (static_cast<unsigned char>(character) >= 0x20U) {
                output.push_back(character);
            }
            break;
        }
    }
    output.push_back('"');
    return output;
}

[[nodiscard]] std::string formatJsonNumber(double value) {
    const double clean = std::isfinite(value) ? (value == 0.0 ? 0.0 : value) : 0.0;
    return std::format("{:.6g}", clean);
}

[[nodiscard]] std::string formatJsonBoolean(bool value) {
    return value ? "true" : "false";
}

[[nodiscard]] std::string_view targetKindKey(SurfaceInspectionTargetKind targetKind) noexcept {
    switch (targetKind) {
    case SurfaceInspectionTargetKind::ScreenRay:
        return "screenRay";
    case SurfaceInspectionTargetKind::WorldRay:
        return "worldRay";
    case SurfaceInspectionTargetKind::GeographicPoint:
        break;
    }
    return "geographicPoint";
}

} // namespace

std::string formatSurfacePointInspectionJson(const SurfacePointInspectionReport& report) {
    const auto& primaryMaterial = lookupSurfaceMatterClassDescriptor(report.material.primaryMaterialRowIndex);
    const auto& secondaryMaterial = lookupSurfaceMatterClassDescriptor(report.material.secondaryMaterialRowIndex);

    std::string archetypesJson = "[";
    for (std::size_t index = 0U; index < report.geology.archetypeWeights.size(); ++index) {
        const auto& entry = report.geology.archetypeWeights[index];
        if (index > 0U) {
            archetypesJson += ',';
        }
        archetypesJson +=
            std::format("{{\"identifier\":{},\"displayLabel\":{},\"weight\":{}}}",
                        escapeJsonString(terrainArchetypes::archetypeIdentifierStableKey(entry.identifier)),
                        escapeJsonString(terrainArchetypes::archetypeIdentifierDisplayLabel(entry.identifier)),
                        formatJsonNumber(entry.weight));
    }
    archetypesJson += ']';

    std::string operatorsJson = "[";
    for (std::size_t index = 0U; index < report.geology.liveMeso.activeOperators.size(); ++index) {
        const auto& entry = report.geology.liveMeso.activeOperators[index];
        if (index > 0U) {
            operatorsJson += ',';
        }
        operatorsJson +=
            std::format("{{\"operatorName\":{},\"weight\":{},\"iterationCount\":{},\"parameterSummary\":{}}}",
                        escapeJsonString(entry.operatorName), formatJsonNumber(entry.weight), entry.iterationCount,
                        escapeJsonString(entry.parameterSummary));
    }
    operatorsJson += ']';

    const auto& camera = report.camera;
    const auto& location = report.location;
    const auto& fields = report.geology.fields;
    const auto& anchor = report.geology.anchorSlot;
    const auto& liveMeso = report.geology.liveMeso;
    const auto& material = report.material;
    const auto& isolation = report.isolation;

    std::string output;
    output.reserve(3072U);
    output +=
        std::format("{{\"hit\":{},\"worldSeed\":\"{}\",\"planetaryTimeSeconds\":{},\"planetaryAgeGigayears\":{},",
                    formatJsonBoolean(report.hit), report.worldSeed, formatJsonNumber(report.planetaryTimeSeconds),
                    formatJsonNumber(report.planetaryAgeGigayears));

    output += std::format(
        "\"cameraState\":{{\"latitudeDegrees\":{},\"longitudeDegrees\":{},\"altitudeMeters\":{},"
        "\"eyeElevationMeters\":{},\"yawDegrees\":{},\"pitchDegrees\":{},\"yawRadians\":{},\"pitchRadians\":{},"
        "\"verticalFieldOfViewDegrees\":{},\"chartEastMeters\":{},\"chartSouthMeters\":{},\"flying\":{}}},",
        formatJsonNumber(camera.latitudeDegrees), formatJsonNumber(camera.longitudeDegrees),
        formatJsonNumber(camera.altitudeMeters), formatJsonNumber(camera.eyeElevationMeters),
        formatJsonNumber(camera.yawDegrees), formatJsonNumber(camera.pitchDegrees), formatJsonNumber(camera.yawRadians),
        formatJsonNumber(camera.pitchRadians), formatJsonNumber(camera.verticalFieldOfViewDegrees),
        formatJsonNumber(camera.chartEastMeters), formatJsonNumber(camera.chartSouthMeters),
        formatJsonBoolean(camera.flying));

    output += std::format(
        "\"locationAndMesh\":{{\"targetKind\":{},\"hitSource\":{},\"meshLevelOfDetailBand\":{},"
        "\"screenNormalizedX\":{},\"screenNormalizedY\":{},\"latitudeDegrees\":{},\"longitudeDegrees\":{},"
        "\"altitudeMeters\":{},\"elevationAboveReferenceMeters\":{},\"seaLevelReferenceMeters\":{},"
        "\"worldPositionMeters\":[{},{},{}],\"localChartMeters\":{{\"east\":{},\"south\":{}}},"
        "\"hitDistanceMeters\":{},\"surfaceNormal\":[{},{},{}],\"slopeDegrees\":{},\"aspectDegrees\":{},"
        "\"raymarchStepCount\":{}}},",
        escapeJsonString(targetKindKey(location.targetKind)),
        escapeJsonString(surfaceInspectionHitSourceKey(location.hitSource)),
        escapeJsonString(surfaceMeshLevelOfDetailBandLabel(location.meshLevelOfDetailBand)),
        formatJsonNumber(location.screenNormalizedX), formatJsonNumber(location.screenNormalizedY),
        formatJsonNumber(location.latitudeDegrees), formatJsonNumber(location.longitudeDegrees),
        formatJsonNumber(location.altitudeMeters), formatJsonNumber(location.elevationAboveReferenceMeters),
        formatJsonNumber(location.seaLevelReferenceMeters), formatJsonNumber(location.worldPositionMeters.x),
        formatJsonNumber(location.worldPositionMeters.y), formatJsonNumber(location.worldPositionMeters.z),
        formatJsonNumber(location.localChartEastMeters), formatJsonNumber(location.localChartSouthMeters),
        formatJsonNumber(location.hitDistanceMeters), formatJsonNumber(location.surfaceNormalWorldUnit.x),
        formatJsonNumber(location.surfaceNormalWorldUnit.y), formatJsonNumber(location.surfaceNormalWorldUnit.z),
        formatJsonNumber(location.slopeDegrees), formatJsonNumber(location.aspectDegrees), location.raymarchStepCount);

    output += std::format(
        "\"geologyAndMeso\":{{\"columnIndex\":{},\"archetypeFallback\":{},\"archetypeWeights\":{},"
        "\"liveMesoSamplerAvailable\":{},\"mesoTileKey\":{{\"tileEast\":{},\"tileSouth\":{}}},"
        "\"mesoTileStatus\":{},\"mesoSeedElevationMeters\":{},\"mesoEvolvedElevationMeters\":{},"
        "\"mesoElevationDeltaMeters\":{},\"activeMesoRecipeName\":{},\"nearestCatalogRecipeName\":{},"
        "\"nearestCatalogRecipeSimilarity\":{},\"activeMesoOperators\":{},",
        report.geology.columnIndex, formatJsonBoolean(report.geology.archetypeFallback), archetypesJson,
        formatJsonBoolean(report.geology.liveMesoSamplerAvailable), liveMeso.tileEastIndex, liveMeso.tileSouthIndex,
        escapeJsonString(mesoTileInspectionStatusKey(liveMeso.status)), formatJsonNumber(liveMeso.seedElevationMeters),
        formatJsonNumber(liveMeso.evolvedElevationMeters), formatJsonNumber(liveMeso.elevationDeltaMeters),
        escapeJsonString(liveMeso.recipeLabel), escapeJsonString(liveMeso.nearestCatalogRecipeName),
        formatJsonNumber(liveMeso.nearestCatalogRecipeSimilarity), operatorsJson);

    output += std::format(
        "\"multiscaleFields\":{{\"regionalReliefMeters\":{},\"signedMesoReliefMeters\":{},\"slopeTangent\":{},"
        "\"curvaturePerMeter\":{},\"ridgeCrest\":{},\"midslopeGradient\":{},\"valleyFloor\":{},"
        "\"plateauEscarpment\":{},\"drainageAccumulation\":{},\"enclosedBasin\":{},"
        "\"prevailingWindAzimuthDegrees\":{},\"prevailingWindSpeedMetersPerSecond\":{},\"windExposure\":{},"
        "\"aridityIndex\":{},\"runoffCubicMetersPerSecond\":{},\"impactCraterMask\":{},"
        "\"faultShearStrainRatePerSecond\":{},\"brittleDamage\":{},\"orogenicBeltEnvelope\":{},"
        "\"watershedConvergence\":{},\"macroStructuralIntensity\":{},\"outcropExposure\":{},\"escarpmentRim\":{},"
        "\"footslopeApron\":{},\"channelBench\":{},\"coastalPromontory\":{}}},",
        formatJsonNumber(fields.regionalReliefMeters), formatJsonNumber(fields.signedMesoReliefMeters),
        formatJsonNumber(fields.slopeTangent), formatJsonNumber(fields.curvaturePerMeter),
        formatJsonNumber(fields.ridgeCrest), formatJsonNumber(fields.midslopeGradient),
        formatJsonNumber(fields.valleyFloor), formatJsonNumber(fields.plateauEscarpment),
        formatJsonNumber(fields.drainageAccumulation), formatJsonNumber(fields.enclosedBasin),
        formatJsonNumber(fields.prevailingWindAzimuthDegrees),
        formatJsonNumber(fields.prevailingWindSpeedMetersPerSecond), formatJsonNumber(fields.windExposure),
        formatJsonNumber(fields.aridityIndex), formatJsonNumber(fields.runoffCubicMetersPerSecond),
        formatJsonNumber(fields.impactCraterMask), formatJsonNumber(fields.faultShearStrainRatePerSecond),
        formatJsonNumber(fields.brittleDamage), formatJsonNumber(fields.orogenicBeltEnvelope),
        formatJsonNumber(fields.watershedConvergence), formatJsonNumber(fields.macroStructuralIntensity),
        formatJsonNumber(fields.outcropExposure), formatJsonNumber(fields.escarpmentRim),
        formatJsonNumber(fields.footslopeApron), formatJsonNumber(fields.channelBench),
        formatJsonNumber(fields.coastalPromontory));

    output +=
        std::format("\"surfaceAnchorSlot\":{{\"mechanismName\":{},\"availabilityMask\":{},\"scaleBand\":{},"
                    "\"scaleMeters\":{},\"influenceRadiusMeters\":{},\"slotStrength\":{},\"featureAmplitudeMeters\":{},"
                    "\"naturalRestFactor\":{},\"bandAOverhangActive\":{}}}}},",
                    escapeJsonString(anchor.mechanismName), anchor.availabilityMask,
                    escapeJsonString(surfaceAnchorScaleBandLabel(anchor.scaleBand)),
                    formatJsonNumber(anchor.scaleMeters), formatJsonNumber(anchor.influenceRadiusMeters),
                    formatJsonNumber(anchor.slotStrength), formatJsonNumber(anchor.featureAmplitudeMeters),
                    formatJsonNumber(anchor.naturalRestFactor), formatJsonBoolean(anchor.bandAOverhangActive));

    output += std::format(
        "\"materialAndState\":{{\"primaryMaterialRowIndex\":{},\"primaryMaterialKey\":{},\"primaryMaterialName\":{},"
        "\"primaryBlendWeight\":{},\"secondaryMaterialRowIndex\":{},\"secondaryMaterialKey\":{},"
        "\"secondaryMaterialName\":{},\"secondaryBlendWeight\":{},\"roughness\":{},\"metallic\":{},\"porosity\":{},"
        "\"temperatureKelvin\":{},\"annualMeanTemperatureKelvin\":{},\"seasonalTemperatureOffsetKelvin\":{},"
        "\"diurnalTemperatureOffsetKelvin\":{},\"precipitationSolidFraction\":{},\"surfaceFrostPotential\":{},"
        "\"thermalCycleActive\":{},\"pressureBar\":{},\"wetness\":{},\"poreMoisture\":{},\"waterDepthMeters\":{},"
        "\"snowIceDepthMeters\":{},\"sedimentThicknessMeters\":{},\"soilThicknessMeters\":{},\"bedrockHardness\":{},"
        "\"exposedStratigraphyAvailable\":{},\"constituentFractions\":{{\"maficSilicate\":{},\"felsicSilicate\":{},"
        "\"clastic\":{},\"carbonate\":{},\"evaporite\":{},\"surfaceIron\":{}}}}},",
        static_cast<unsigned>(material.primaryMaterialRowIndex), escapeJsonString(primaryMaterial.stableKey),
        escapeJsonString(primaryMaterial.displayName), formatJsonNumber(material.primaryBlendWeight),
        static_cast<unsigned>(material.secondaryMaterialRowIndex), escapeJsonString(secondaryMaterial.stableKey),
        escapeJsonString(secondaryMaterial.displayName), formatJsonNumber(material.secondaryBlendWeight),
        formatJsonNumber(material.roughness), formatJsonNumber(material.metallic), formatJsonNumber(material.porosity),
        formatJsonNumber(material.temperatureKelvin), formatJsonNumber(material.annualMeanTemperatureKelvin),
        formatJsonNumber(material.seasonalTemperatureOffsetKelvin),
        formatJsonNumber(material.diurnalTemperatureOffsetKelvin),
        formatJsonNumber(material.precipitationSolidFraction), formatJsonNumber(material.surfaceFrostPotential),
        formatJsonBoolean(material.thermalCycleActive), formatJsonNumber(material.pressureBar),
        formatJsonNumber(material.wetness), formatJsonNumber(material.poreMoisture),
        formatJsonNumber(material.waterDepthMeters), formatJsonNumber(material.snowIceDepthMeters),
        formatJsonNumber(material.sedimentThicknessMeters), formatJsonNumber(material.soilThicknessMeters),
        formatJsonNumber(material.bedrockHardness), formatJsonBoolean(material.exposedStratigraphyAvailable),
        formatJsonNumber(material.maficSilicateFraction), formatJsonNumber(material.felsicSilicateFraction),
        formatJsonNumber(material.clasticFraction), formatJsonNumber(material.carbonateFraction),
        formatJsonNumber(material.evaporiteFraction), formatJsonNumber(material.surfaceIronFraction));

    output += std::format(
        "\"isolationKeys\":{{\"mesoRecipeName\":{},\"catalogSpecimenIdentifier\":{},\"sandboxSceneIdentifier\":{},"
        "\"materialRowIndex\":{},\"catalogMatterClassArgument\":{},\"reproduction\":{}}}}}",
        escapeJsonString(isolation.mesoRecipeName), escapeJsonString(isolation.catalogSpecimenIdentifier),
        escapeJsonString(isolation.sandboxSceneIdentifier), static_cast<unsigned>(material.primaryMaterialRowIndex),
        escapeJsonString(isolation.catalogMatterClassArgument), escapeJsonString(isolation.reproduction));

    return output;
}

} // namespace derivean::engine::surfaceInspection
