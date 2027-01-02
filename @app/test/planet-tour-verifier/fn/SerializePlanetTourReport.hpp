#pragma once

#include "planet-tour-verifier/schema/PlanetTourVerificationReport.hpp"

#include <cmath>
#include <expected>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <string>
#include <utility>

namespace derivean::application::planetTour {

namespace detail {

[[nodiscard]] inline double roundThreeDecimals(double value) noexcept {
    if (!std::isfinite(value)) {
        return 0.0;
    }
    const double rounded = std::round(value * 1000.0) / 1000.0;
    return rounded == 0.0 ? 0.0 : rounded;
}

[[nodiscard]] inline nlohmann::json serializeHighDynamicRangeAudit(const HighDynamicRangeBufferAudit& audit) {
    return nlohmann::json{
        {"bufferLabel", audit.bufferLabel},
        {"pixelFormat", audit.pixelFormatName},
        {"widthPixels", audit.widthPixels},
        {"heightPixels", audit.heightPixels},
        {"totalPixelCount", audit.totalPixelCount},
        {"nanPixelCount", audit.notANumberPixelCount},
        {"infPixelCount", audit.infinityPixelCount},
        {"negativeChannelPixelCount", audit.negativeChannelPixelCount},
        {"nonZeroPixelCount", audit.nonZeroPixelCount},
        {"maximumFiniteRadiance", roundThreeDecimals(audit.maximumFiniteRadiance)},
        {"meanLuminance", roundThreeDecimals(audit.meanLuminance)},
        {"present", audit.present},
        {"readbackSucceeded", audit.readbackSucceeded},
        {"passed", audit.isZeroNotANumberAndInfinity()},
    };
}

[[nodiscard]] inline nlohmann::json serializeJoltProbe(const JoltCollisionProbeReport& probe) {
    return nlohmann::json{
        {"volumetricFieldReady", probe.volumetricFieldReady},
        {"signedDistanceBubbleNanCount", probe.signedDistanceBubbleNotANumberCount},
        {"signedDistanceBubbleInfCount", probe.signedDistanceBubbleInfinityCount},
        {"executedPhysicsStepCount", probe.executedPhysicsStepCount},
        {"initialFeetElevationMeters", roundThreeDecimals(probe.initialFeetElevationMeters)},
        {"settledFeetElevationMeters", roundThreeDecimals(probe.settledFeetElevationMeters)},
        {"minimumFeetElevationMeters", roundThreeDecimals(probe.minimumFeetElevationMeters)},
        {"finalFeetElevationMeters", roundThreeDecimals(probe.finalFeetElevationMeters)},
        {"minimumSignedDistanceMeters", roundThreeDecimals(probe.minimumSignedDistanceMeters)},
        {"minimumDropBelowSettledMeters", roundThreeDecimals(probe.minimumDropBelowSettledMeters)},
        {"minimumPostSettleRadialVelocityMetersPerSecond",
         roundThreeDecimals(probe.minimumPostSettleRadialVelocityMetersPerSecond)},
        {"settledGroundedBeforeJump", probe.settledGroundedBeforeJump},
        {"endedGrounded", probe.endedGrounded},
        {"allStatesFinite", probe.allStatesFinite},
        {"exitedCollisionBubbleBottom", probe.exitedCollisionBubbleBottom},
        {"fallThroughDetected", probe.fallThroughDetected},
        {"failureReason", probe.failureReason},
        {"passed", probe.passed()},
    };
}

} // namespace detail

[[nodiscard]] inline nlohmann::json serializePlanetTourReportToJson(const PlanetTourVerificationReport& report) {
    nlohmann::json stopsJson = nlohmann::json::array();
    for (const TourStopVerificationReport& stopReport : report.stopReports) {
        stopsJson.push_back(nlohmann::json{
            {"stopIndex", stopReport.pose.stopIndex},
            {"identifier", stopReport.pose.stableIdentifier},
            {"displayTitle", stopReport.pose.displayTitle},
            {"latitudeDegrees", detail::roundThreeDecimals(stopReport.pose.latitudeDegrees)},
            {"longitudeDegrees", detail::roundThreeDecimals(stopReport.pose.longitudeDegrees)},
            {"groundElevationMeters", detail::roundThreeDecimals(stopReport.pose.groundElevationMeters)},
            {"waterDepthMeters", detail::roundThreeDecimals(stopReport.pose.waterDepthMeters)},
            {"solarElevationDegrees", detail::roundThreeDecimals(stopReport.pose.solarElevationDegrees)},
            {"scenicAltitudeMeters", detail::roundThreeDecimals(stopReport.pose.scenicAltitudeMeters)},
            {"resolutionSummary", stopReport.pose.resolutionSummary},
            {"scenicMeanSurfaceLuminance", detail::roundThreeDecimals(stopReport.scenicMeanSurfaceLuminance)},
            {"stopWallMilliseconds", detail::roundThreeDecimals(stopReport.stopWallMilliseconds)},
            {"screenshotCaptured", stopReport.screenshotCaptured},
            {"gpuValidationErrorCount", stopReport.gpuValidationErrorCount},
            {"hdrBuffers",
             {
                 {"sceneHdr", detail::serializeHighDynamicRangeAudit(stopReport.sceneHighDynamicRangeAudit)},
                 {"temporalAntialiasingHdr",
                  detail::serializeHighDynamicRangeAudit(stopReport.temporalAntialiasingAudit)},
                 {"bloomMipZero", detail::serializeHighDynamicRangeAudit(stopReport.bloomMipZeroAudit)},
             }},
            {"joltProbe", detail::serializeJoltProbe(stopReport.joltProbe)},
            {"passed", stopReport.passed},
            {"failureReasons", stopReport.failureReasons},
        });
    }

    return nlohmann::json{
        {"schemaVersion", report.schemaVersion},
        {"verifierName", report.verifierName},
        {"gitRevision", report.gitRevision},
        {"platform", report.platformKey},
        {"gpuDriver", report.gpuDriverName},
        {"gpuValidationEnabled", report.gpuValidationEnabled},
        {"planetInitializationMode", report.planetInitializationMode},
        {"planetSeed", report.configuration.planetSeed},
        {"surfaceRefinements", report.configuration.surfaceRefinements},
        {"tileResolution",
         {
             {"widthPixels", report.configuration.tileWidthPixels},
             {"heightPixels", report.configuration.tileHeightPixels},
         }},
        {"contactSheetPath", report.configuration.outputContactSheetPath.string()},
        {"contactSheetWritten", report.contactSheetWritten},
        {"timing",
         {
             {"startupMilliseconds", detail::roundThreeDecimals(report.startupMilliseconds)},
             {"totalWallMilliseconds", detail::roundThreeDecimals(report.totalWallMilliseconds)},
         }},
        {"summary",
         {
             {"stopCount", report.stopReports.size()},
             {"hdrNanPixelCount", report.totalHighDynamicRangeNotANumberPixels},
             {"hdrInfPixelCount", report.totalHighDynamicRangeInfinityPixels},
             {"gpuValidationErrorCount", report.totalGpuValidationErrorCount},
             {"joltFallThroughCount", report.totalJoltFallThroughCount},
             {"passed", report.passed},
         }},
        {"gpuValidationMessages", report.gpuValidationMessages},
        {"stops", std::move(stopsJson)},
    };
}

[[nodiscard]] inline std::expected<void, std::string> writePlanetTourJsonDocument(
    const std::filesystem::path& outputPath, const nlohmann::json& document) {
    std::error_code filesystemError;
    if (outputPath.has_parent_path()) {
        std::filesystem::create_directories(outputPath.parent_path(), filesystemError);
        if (filesystemError) {
            return std::unexpected("Could not create parent directory for " + outputPath.string() + ": " +
                                   filesystemError.message());
        }
    }
    std::filesystem::path temporaryPath = outputPath;
    temporaryPath += ".part";
    {
        std::ofstream outputStream(temporaryPath, std::ios::binary | std::ios::trunc);
        if (!outputStream) {
            return std::unexpected("Could not open JSON output file for writing: " + temporaryPath.string());
        }
        outputStream << document.dump(2) << '\n';
        outputStream.close();
        if (!outputStream) {
            std::filesystem::remove(temporaryPath, filesystemError);
            return std::unexpected("Failed writing JSON output file: " + temporaryPath.string());
        }
    }
    std::filesystem::rename(temporaryPath, outputPath, filesystemError);
    if (filesystemError) {
        std::filesystem::remove(temporaryPath, filesystemError);
        return std::unexpected("Failed finalizing JSON output file: " + filesystemError.message());
    }
    return {};
}

} // namespace derivean::application::planetTour
