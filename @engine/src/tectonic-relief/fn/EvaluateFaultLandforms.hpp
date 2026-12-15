#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SphericalNoiseField.hpp"
#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

struct LandformEvaluation {
    double elevationOffsetMeters = 0.0;
    double albedoContrastFactor = 0.0;
    bool hasOverhang = false;
    double overhangFloorOffsetMeters = 0.0;
    double overhangCeilingOffsetMeters = 0.0;
};

[[nodiscard]] inline double wrapUnitPhase(double coordinateMeters, double wavelengthMeters) noexcept {
    const double scaled = coordinateMeters / wavelengthMeters;
    return scaled - std::floor(scaled);
}

// Smooth C^1 asymmetric thrust-fold profile with exact analytical mean = 0.0 over [0, 1).
[[nodiscard]] inline double evaluateAsymmetricThrustWave(double phaseFraction, double frontFaceFraction) noexcept {
    if (phaseFraction < frontFaceFraction) {
        return -1.0 + 2.0 * evaluateSmoothstepUnit(phaseFraction / frontFaceFraction);
    }
    return 1.0 - 2.0 * evaluateSmoothstepUnit((phaseFraction - frontFaceFraction) / (1.0 - frontFaceFraction));
}

// Exact zero-mean symmetric terraced graben-and-horst profile (---\ /---) on t in [0, 1].
[[nodiscard]] inline double evaluateTerracedGrabenWave(double foldedPhase, double scarpHalfWidth) noexcept {
    const double lowerTerrace =
        0.55 * evaluateSmoothstepUnit((foldedPhase - (0.33 - scarpHalfWidth)) / (2.0 * scarpHalfWidth));
    const double upperTerrace =
        0.45 * evaluateSmoothstepUnit((foldedPhase - (0.57 - scarpHalfWidth)) / (2.0 * scarpHalfWidth));
    return 2.0 * ((lowerTerrace + upperTerrace) - terracedRiftStepMeanValue);
}

// Evaluates Anderson (~29.5 deg) convergent thrust mountain belt, sculpted alpine spurs, and cantilevered 3D overhangs.
[[nodiscard]] inline LandformEvaluation evaluateThrustBeltLandform(const TectonicColumnDescriptor& descriptor,
                                                                   double crossStrikeWarpedMeters,
                                                                   double alongStrikeMeters, double strikeEnvelope,
                                                                   double regionalMassifRidge, double alpineCragNoise,
                                                                   double dominantVertexWeight,
                                                                   bool allowOverhang) noexcept {
    LandformEvaluation result{};
    const double intensity = descriptor.thrustIntensity;
    if (!(intensity > 1.0e-4)) {
        return result;
    }

    // Lower Anderson thrust dip produces stronger front-to-back fold asymmetry.
    const double frontFaceFraction = std::clamp(0.20 + 0.09 * descriptor.faultDipTangent, 0.22, 0.36);

    const double macroPhase = wrapUnitPhase(crossStrikeWarpedMeters, macroThrustBeltWavelengthMeters);
    const double macroWave = evaluateAsymmetricThrustWave(macroPhase, frontFaceFraction);
    const double macroElevation =
        intensity * maximumThrustMacroAmplitudeMeters * macroWave * (0.68 + 0.32 * strikeEnvelope);

    const double secondaryPhase =
        wrapUnitPhase(crossStrikeWarpedMeters + 1'420.0, secondaryThrustRidgeWavelengthMeters);
    const double secondaryWave = evaluateAsymmetricThrustWave(secondaryPhase, frontFaceFraction);
    const double secondaryElevation =
        intensity * maximumThrustSecondaryAmplitudeMeters * secondaryWave * (0.72 + 0.28 * strikeEnvelope);

    // 3D transverse alpine arêtes and pyramidal peak spurs eliminate repetitive 1D ribbon banding.
    const double massifSpurElevation =
        intensity * 350.0 * regionalMassifRidge * (0.60 + 0.40 * std::max(0.0, macroWave));

    const double scarpPhase = wrapUnitPhase(crossStrikeWarpedMeters, mesoThrustScarpWavelengthMeters);
    const double scarpAmplitude = intensity * maximumThrustScarpAmplitudeMeters;
    const double scarpWave = evaluateAsymmetricThrustWave(scarpPhase, frontFaceFraction);
    double scarpElevation = scarpAmplitude * scarpWave;

    const double cragElevation = intensity * 46.0 * alpineCragNoise * (0.60 + 0.40 * std::abs(macroWave));

    // Cantilevered 3D Anderson thrust-sheet overhang (---/ /---) along the footwall contact of steep thrust scarps.
    if (allowOverhang && intensity >= minimumThrustOverhangIntensity &&
        dominantVertexWeight > minimumThrustOverhangDominantWeight) {
        const double weightFade = evaluateSmoothstepUnit((dominantVertexWeight - minimumThrustOverhangDominantWeight) /
                                                         (1.0 - minimumThrustOverhangDominantWeight));
        const double alongPhase = wrapUnitPhase(alongStrikeMeters, alongStrikeOverhangWavelengthMeters);
        // Fast zero-trig triangle-based lobe envelope for natural finite-width rock ledges along strike.
        const double ledgeRaw = 1.0 - 2.0 * std::abs(2.0 * alongPhase - 1.0);
        const double ledgeEnvelope = evaluateSmoothstepUnit((ledgeRaw - 0.12) / 0.88);
        const double effectiveOverhangWidth = maximumThrustOverhangWidthMeters * intensity * weightFade * ledgeEnvelope;

        constexpr double overhangContactPhase = 0.095;
        const double distanceIntoFootwallMeters = (overhangContactPhase - scarpPhase) * mesoThrustScarpWavelengthMeters;

        if (effectiveOverhangWidth > 4.5 && distanceIntoFootwallMeters > 0.0 &&
            distanceIntoFootwallMeters < effectiveOverhangWidth) {
            const double contactWave = evaluateAsymmetricThrustWave(overhangContactPhase, frontFaceFraction);
            const double baseHeightWithoutScarp =
                macroElevation + secondaryElevation + massifSpurElevation + cragElevation;
            const double footwallElevation = baseHeightWithoutScarp + scarpElevation;
            const double hangingWallContactElevation = baseHeightWithoutScarp + scarpAmplitude * contactWave;

            const double ceilingHeightAboveFloor = distanceIntoFootwallMeters * descriptor.faultDipTangent;
            const double minimumRoofHeight =
                effectiveOverhangWidth * descriptor.faultDipTangent + minimumOverhangRoofThicknessMeters + 0.75;
            const double maximumRoofHeight =
                std::max(hangingWallContactElevation - footwallElevation, minimumRoofHeight + 2.5);
            const double noseFraction = distanceIntoFootwallMeters / effectiveOverhangWidth;
            const double cantileveredRoofAboveFloor =
                interpolateLinear(maximumRoofHeight, minimumRoofHeight, evaluateSmoothstepUnit(noseFraction));

            if (ceilingHeightAboveFloor >= minimumOverhangOpeningMeters &&
                cantileveredRoofAboveFloor >= ceilingHeightAboveFloor + minimumOverhangRoofThicknessMeters) {
                scarpElevation = (footwallElevation + cantileveredRoofAboveFloor) - baseHeightWithoutScarp;
                result.hasOverhang = true;
                result.overhangFloorOffsetMeters = footwallElevation;
                result.overhangCeilingOffsetMeters = footwallElevation + ceilingHeightAboveFloor;
            }
        }
    }

    result.elevationOffsetMeters =
        macroElevation + secondaryElevation + massifSpurElevation + scarpElevation + cragElevation;
    result.albedoContrastFactor =
        std::clamp(0.50 * macroWave + 0.35 * regionalMassifRidge + 0.25 * secondaryWave, -1.0, 1.0);
    return result;
}

// Evaluates Anderson (~60.5 deg) extensional normal-fault rift valley (---\ /---) with rugged conjugate scarps.
[[nodiscard]] inline LandformEvaluation evaluateRiftValleyLandform(const TectonicColumnDescriptor& descriptor,
                                                                   double crossStrikeWarpedMeters,
                                                                   double strikeEnvelope, double regionalMassifRidge,
                                                                   double alpineCragNoise) noexcept {
    LandformEvaluation result{};
    const double intensity = descriptor.riftIntensity;
    if (!(intensity > 1.0e-4)) {
        return result;
    }

    // Steeper Anderson normal dip (~60.5 deg) produces dramatic stepped conjugate graben escarpments.
    const double scarpHalfWidth = std::clamp(0.068 / std::max(descriptor.faultDipTangent, 0.7), 0.026, 0.052);
    const double enEchelonOffsetMeters = 240.0 * regionalMassifRidge;

    const double macroPhase =
        wrapUnitPhase(crossStrikeWarpedMeters + enEchelonOffsetMeters, macroRiftGrabenWavelengthMeters);
    const double macroFolded = std::abs(2.0 * macroPhase - 1.0);
    const double macroGraben = evaluateTerracedGrabenWave(macroFolded, scarpHalfWidth);
    const double macroElevation =
        intensity * maximumRiftMacroAmplitudeMeters * macroGraben * (0.72 + 0.28 * strikeEnvelope);

    const double mesoPhase =
        wrapUnitPhase(crossStrikeWarpedMeters + 340.0 + 180.0 * alpineCragNoise, mesoRiftScarpWavelengthMeters);
    const double mesoFolded = std::abs(2.0 * mesoPhase - 1.0);
    const double mesoTerrace = evaluateTerracedGrabenWave(mesoFolded, scarpHalfWidth * 1.35);
    const double mesoElevation = intensity * maximumRiftScarpAmplitudeMeters * mesoTerrace;

    // Cross-cutting canyon spurs & rugged horst headlands break up linear fault benches naturally.
    const double canyonSpurElevation = intensity * 195.0 * regionalMassifRidge + intensity * 56.0 * alpineCragNoise;

    result.elevationOffsetMeters = macroElevation + mesoElevation + canyonSpurElevation;
    result.albedoContrastFactor =
        std::clamp(0.55 * macroGraben + 0.30 * regionalMassifRidge + 0.20 * mesoTerrace, -1.0, 1.0);
    return result;
}

// Evaluates vertical (90 deg) strike-slip shear corridor (---| |---) with sag trench and paired pressure ridges.
[[nodiscard]] inline LandformEvaluation evaluateStrikeSlipLandform(const TectonicColumnDescriptor& descriptor,
                                                                   double crossStrikeWarpedMeters,
                                                                   double strikeEnvelope, double regionalMassifRidge,
                                                                   double alpineCragNoise) noexcept {
    LandformEvaluation result{};
    const double intensity = descriptor.strikeSlipIntensity;
    if (!(intensity > 1.0e-4)) {
        return result;
    }

    const double corridorPhase = wrapUnitPhase(crossStrikeWarpedMeters, macroStrikeSlipCorridorWavelengthMeters);
    const double folded = std::abs(2.0 * corridorPhase - 1.0);
    const double sagTrough = -1.35 * (1.0 - evaluateSmoothstepUnit(folded / 0.16));
    const double pressureRidge = 1.15 * std::exp(-((folded - 0.34) * (folded - 0.34)) / (2.0 * 0.10 * 0.10));
    constexpr double profileAnalyticalMean = 0.1805;
    const double shearWave = (sagTrough + pressureRidge) - profileAnalyticalMean;

    result.elevationOffsetMeters =
        intensity * maximumStrikeSlipAmplitudeMeters * shearWave * (0.70 + 0.30 * strikeEnvelope) +
        intensity * 110.0 * regionalMassifRidge + intensity * 36.0 * alpineCragNoise;
    result.albedoContrastFactor = std::clamp(0.70 * shearWave + 0.30 * regionalMassifRidge, -1.0, 1.0);
    return result;
}

} // namespace derivean::engine::tectonicRelief
