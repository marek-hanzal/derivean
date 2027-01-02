#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"

#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"

#include <format>
#include <string_view>

namespace derivean::engine::surfaceInspection {
namespace {

[[nodiscard]] std::string escapeRmlText(std::string_view text) {
    std::string output;
    output.reserve(text.size());
    for (const char character : text) {
        switch (character) {
        case '&':
            output += "&amp;";
            break;
        case '<':
            output += "&lt;";
            break;
        case '>':
            output += "&gt;";
            break;
        default:
            output.push_back(character);
            break;
        }
    }
    return output;
}

[[nodiscard]] std::string buildRowMarkup(std::string_view key, std::string_view value, bool emphasize = false,
                                         bool allowWrap = false) {
    const std::string_view accentClass = emphasize ? " surfaceInspectorAccent" : "";
    const std::string_view wrapClass = allowWrap ? " surfaceInspectorValueWrap" : "";
    return std::format("<div class='surfaceInspectorRow'><div class='surfaceInspectorKey'>{}</div>"
                       "<div class='surfaceInspectorValue{}{}'>{}</div></div>",
                       escapeRmlText(key), accentClass, wrapClass, escapeRmlText(value));
}

} // namespace

SurfaceInspectionOverlayContent formatSurfacePointInspectionOverlayContent(const SurfacePointInspectionReport& report) {
    SurfaceInspectionOverlayContent content{};
    if (!report.hit) {
        content.headerSummary = "MISS · Sky / Beyond 50 km · Click 3D mesh to inspect";
        content.pinLabel.clear();
        content.locationAndMeshMarkup =
            buildRowMarkup("Status", "No surface hit (sky or > 50 km)", true) +
            buildRowMarkup("Cam Lat/Lon",
                           std::format("{} {}",
                                       detail::formatInspectionCoordinateLatitude(report.camera.latitudeDegrees),
                                       detail::formatInspectionCoordinateLongitude(report.camera.longitudeDegrees))) +
            buildRowMarkup("Cam Alt/Mode", std::format("{:.1f} m · {}", report.camera.altitudeMeters,
                                                       report.camera.flying ? "FLY" : "WALK")) +
            buildRowMarkup("Cam Pose",
                           std::format("Yaw {:.1f}° · Pitch {:.1f}° · FOV {:.0f}°", report.camera.yawDegrees,
                                       report.camera.pitchDegrees, report.camera.verticalFieldOfViewDegrees));
        content.mesoAndArchetypeMarkup = buildRowMarkup("Hint", "Left-click any cliff, peak, or ocean pixel");
        content.materialAndStateMarkup = buildRowMarkup(
            "Seed / Age", std::format("{} · {:.3f} Gyr", report.worldSeed, report.planetaryAgeGigayears));
        content.catalogAndReproMarkup = buildRowMarkup("Controls", "LMB Pick · I/Esc Close · Shift+Click Teleport");
        content.footerReproText =
            std::format("REPRO  seed={} lat={:.4f} lon={:.4f} alt={:.1f} yaw={:.3f} pitch={:.3f}", report.worldSeed,
                        report.camera.latitudeDegrees, report.camera.longitudeDegrees, report.camera.altitudeMeters,
                        report.camera.yawRadians, report.camera.pitchRadians);
        return content;
    }

    const auto& location = report.location;
    const auto& geology = report.geology;
    const auto& fields = geology.fields;
    const auto& anchor = geology.anchorSlot;
    const auto& liveMeso = geology.liveMeso;
    const auto& material = report.material;
    const auto& isolation = report.isolation;
    const auto& primaryMaterial = lookupSurfaceMatterClassDescriptor(material.primaryMaterialRowIndex);
    const auto& secondaryMaterial = lookupSurfaceMatterClassDescriptor(material.secondaryMaterialRowIndex);

    content.headerSummary = std::format("{} · {} · {} · {} {} · Click 3D mesh to re-pick",
                                        surfaceMeshLevelOfDetailBandLabel(location.meshLevelOfDetailBand),
                                        surfaceInspectionHitSourceKey(location.hitSource),
                                        detail::formatInspectionCompactDistance(location.hitDistanceMeters),
                                        detail::formatInspectionCoordinateLatitude(location.latitudeDegrees),
                                        detail::formatInspectionCoordinateLongitude(location.longitudeDegrees));
    content.pinLabel = std::format(
        "{} · {}", detail::formatInspectionCompactDistance(location.hitDistanceMeters),
        location.meshLevelOfDetailBand == SurfaceMeshLevelOfDetailBand::BandAThreeDimensionalSdf
            ? "Band A"
            : (location.meshLevelOfDetailBand == SurfaceMeshLevelOfDetailBand::BandBClipmap ? "Band B" : "Band C"));

    // Column 1: LOCATION & MESH
    content.locationAndMeshMarkup =
        buildRowMarkup("Lat/Lon",
                       std::format("{} {}", detail::formatInspectionCoordinateLatitude(location.latitudeDegrees),
                                   detail::formatInspectionCoordinateLongitude(location.longitudeDegrees)),
                       true) +
        buildRowMarkup("Alt/Sea",
                       std::format("{} (sea {:.0f}m)", detail::formatInspectionSignedMeters(location.altitudeMeters),
                                   detail::cleanInspectionDisplayZero(location.seaLevelReferenceMeters, 0.5))) +
        buildRowMarkup("Dist/LOD",
                       std::format("{} · {}", detail::formatInspectionCompactDistance(location.hitDistanceMeters),
                                   surfaceMeshLevelOfDetailBandLabel(location.meshLevelOfDetailBand)),
                       true) +
        buildRowMarkup("HitSrc", std::format("{} ({} st)", surfaceInspectionHitSourceKey(location.hitSource),
                                             location.raymarchStepCount)) +
        buildRowMarkup("Slope/Asp", std::format("{:.1f}° · {:.0f}° {}", location.slopeDegrees, location.aspectDegrees,
                                                detail::inspectionCompassCardinal(location.aspectDegrees))) +
        buildRowMarkup("Chart E/S",
                       std::format("{:+.1f}, {:+.1f} m",
                                   detail::cleanInspectionDisplayZero(location.localChartEastMeters, 0.05),
                                   detail::cleanInspectionDisplayZero(location.localChartSouthMeters, 0.05))) +
        buildRowMarkup("World km",
                       std::format("{:.1f}, {:.1f}, {:.1f}", location.worldPositionMeters.x * 1.0e-3,
                                   location.worldPositionMeters.y * 1.0e-3, location.worldPositionMeters.z * 1.0e-3)) +
        buildRowMarkup("Seed/Age", std::format("{} · {:.3f} Gyr · {} {:.0f}m", report.worldSeed,
                                               report.planetaryAgeGigayears, report.camera.flying ? "FLY" : "WALK",
                                               detail::cleanInspectionDisplayZero(report.camera.altitudeMeters, 0.5)));

    // Column 2: MESO & ARCHETYPE
    const std::string tileSummary =
        liveMeso.status == MesoTileInspectionStatus::OutsideActivePool
            ? std::format("#{} · {}", geology.columnIndex, mesoTileInspectionStatusKey(liveMeso.status))
            : std::format("#{} · ({},{}) [{}]", geology.columnIndex, liveMeso.tileEastIndex, liveMeso.tileSouthIndex,
                          mesoTileInspectionStatusKey(liveMeso.status));
    const std::string mesoElevationSummary =
        liveMeso.status == MesoTileInspectionStatus::OutsideActivePool
            ? "outside 20x20 km pool"
            : std::format("{:.0f} -> {:.0f}m ({:+.1f}m)",
                          detail::cleanInspectionDisplayZero(liveMeso.seedElevationMeters, 0.5),
                          detail::cleanInspectionDisplayZero(liveMeso.evolvedElevationMeters, 0.5),
                          detail::cleanInspectionDisplayZero(liveMeso.elevationDeltaMeters, 0.05));
    const std::string_view shortBandLabel =
        anchor.scaleBand == surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Micro
            ? "Mic"
            : (anchor.scaleBand == surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Medium ? "Med" : "Mac");
    content.mesoAndArchetypeMarkup =
        buildRowMarkup("Col/Tile", tileSummary, true) + buildRowMarkup("Meso dZ", mesoElevationSummary) +
        buildRowMarkup("MesoOps", detail::summarizeActiveMesoOperatorsCompact(liveMeso), true, true) +
        buildRowMarkup("Archetype", detail::summarizeArchetypeBlendCompact(geology)) +
        buildRowMarkup("Rel/Crv",
                       std::format("Rel{:.0f}m Slp{:.2f} Crv{:+.2f}", fields.regionalReliefMeters, fields.slopeTangent,
                                   detail::cleanInspectionDisplayZero(fields.curvaturePerMeter, 0.005))) +
        buildRowMarkup("MesoFld",
                       std::format("R{:.2f} D{:.2f} E{:.2f} O{:.2f}", fields.ridgeCrest, fields.drainageAccumulation,
                                   fields.plateauEscarpment, fields.outcropExposure)) +
        buildRowMarkup("Env/Flt",
                       std::format("W{:.1f}@{:.0f}° A{:.1f} F{:.1e}", fields.prevailingWindSpeedMetersPerSecond,
                                   fields.prevailingWindAzimuthDegrees, fields.aridityIndex,
                                   fields.faultShearStrainRatePerSecond)) +
        buildRowMarkup("Anchor",
                       std::format("{} {} {:.0f}m s{:.2f} r{:.2f}{}", detail::summarizeAnchorMechanismCompact(anchor),
                                   shortBandLabel, anchor.scaleMeters, anchor.slotStrength, anchor.naturalRestFactor,
                                   anchor.bandAOverhangActive ? " [A]" : ""));

    // Column 3: MATERIAL & STATE
    const std::string materialHeadline =
        material.secondaryBlendWeight >= 0.05 && material.secondaryMaterialRowIndex != material.primaryMaterialRowIndex
            ? std::format("#{} {} {:.0f}% + #{} {:.0f}%", static_cast<unsigned>(material.primaryMaterialRowIndex),
                          primaryMaterial.displayName, material.primaryBlendWeight * 100.0,
                          static_cast<unsigned>(material.secondaryMaterialRowIndex),
                          material.secondaryBlendWeight * 100.0)
            : std::format("#{} {}", static_cast<unsigned>(material.primaryMaterialRowIndex),
                          primaryMaterial.displayName);
    const double temperatureCelsius = material.temperatureKelvin - 273.15;
    const std::string temperatureRowValue =
        material.thermalCycleActive
            ? std::format("{:.1f} K ({:+.1f}°C · S{:+.1f} D{:+.1f}) · {:.3f} bar", material.temperatureKelvin,
                          detail::cleanInspectionDisplayZero(temperatureCelsius, 0.05),
                          detail::cleanInspectionDisplayZero(material.seasonalTemperatureOffsetKelvin, 0.05),
                          detail::cleanInspectionDisplayZero(material.diurnalTemperatureOffsetKelvin, 0.05),
                          material.pressureBar)
            : std::format("{:.1f} K ({:+.1f}°C) · {:.3f} bar", material.temperatureKelvin,
                          detail::cleanInspectionDisplayZero(temperatureCelsius, 0.05), material.pressureBar);
    content.materialAndStateMarkup =
        buildRowMarkup("Material", materialHeadline, true) +
        buildRowMarkup("Optics", std::format("R{:.2f} M{:.2f} P{:.2f} H{:.2f}", material.roughness, material.metallic,
                                             material.porosity, material.bedrockHardness)) +
        buildRowMarkup("T / P", temperatureRowValue) +
        buildRowMarkup("Hydro", std::format("Wet{:.2f} Pore{:.2f} H2O {:.1f}m", material.wetness, material.poreMoisture,
                                            material.waterDepthMeters)) +
        buildRowMarkup("Cover", std::format("Snw{:.1f}m Sed{:.1f}m Sol{:.1f}m", material.snowIceDepthMeters,
                                            material.sedimentThicknessMeters, material.soilThicknessMeters)) +
        buildRowMarkup("Silicate",
                       std::format("Maf {:.0f}% · Fel {:.0f}% · Clst {:.0f}%", material.maficSilicateFraction * 100.0,
                                   material.felsicSilicateFraction * 100.0, material.clasticFraction * 100.0)) +
        buildRowMarkup("Chem",
                       std::format("Carb {:.0f}% · Evap {:.0f}% · Fe {:.1f}%", material.carbonateFraction * 100.0,
                                   material.evaporiteFraction * 100.0, material.surfaceIronFraction * 100.0)) +
        buildRowMarkup("2nd Mat",
                       std::format("#{} {} ({:.0f}%)", static_cast<unsigned>(material.secondaryMaterialRowIndex),
                                   secondaryMaterial.displayName, material.secondaryBlendWeight * 100.0));

    // Column 4: CATALOG / REPRO
    const std::string recipeDisplay =
        liveMeso.nearestCatalogRecipeSimilarity > 0.01
            ? std::format("{} ({:.0f}%)", isolation.mesoRecipeName, liveMeso.nearestCatalogRecipeSimilarity * 100.0)
            : isolation.mesoRecipeName;
    content.catalogAndReproMarkup =
        buildRowMarkup("MesoRec", recipeDisplay, true) +
        buildRowMarkup("Catalog", std::format("--specimen {}", isolation.catalogSpecimenIdentifier), true) +
        buildRowMarkup("Matter", isolation.catalogMatterClassArgument) +
        buildRowMarkup("Sandbox", isolation.sandboxSceneIdentifier) +
        buildRowMarkup("CamPose", std::format("Yaw {:.1f}° · Pit {:.1f}° · FOV {:.0f}°", report.camera.yawDegrees,
                                              report.camera.pitchDegrees, report.camera.verticalFieldOfViewDegrees)) +
        buildRowMarkup("CamLoc",
                       std::format("{} {}", detail::formatInspectionCoordinateLatitude(report.camera.latitudeDegrees),
                                   detail::formatInspectionCoordinateLongitude(report.camera.longitudeDegrees)));
    content.footerReproText = std::format("REPRO  {}  |  --specimen {} {}  |  sandbox={}", isolation.reproduction,
                                          isolation.catalogSpecimenIdentifier, isolation.catalogMatterClassArgument,
                                          isolation.sandboxSceneIdentifier);

    return content;
}

} // namespace derivean::engine::surfaceInspection
