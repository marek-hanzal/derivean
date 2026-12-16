#pragma once

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceBolides {

[[nodiscard]] inline bool hasActiveLiveBolideCraters(const LiveBolideCraterLedger* ledger) noexcept {
    return ledger != nullptr && !ledger->craters.empty();
}

// Analytical Stefan-Boltzmann radiative-conductive cooling of the fresh shock-heated crater floor:
// strictly monotonically decreasing from peakShockFloorTemperatureKelvin at t = impactTimestamp toward
// ambientFloorTemperatureKelvin, dt-invariant and exact in closed form at any planetary age.
[[nodiscard]] inline double evaluateBolideCraterFloorTemperatureKelvin(
    const PersistentBolideCraterEdit& craterEdit, const ExactBolideTimestamp& currentTimestamp) noexcept {
    const double ambientKelvin = std::max(craterEdit.ambientFloorTemperatureKelvin, 0.0);
    const double peakKelvin = std::max(craterEdit.peakShockFloorTemperatureKelvin, ambientKelvin);
    const double initialExcessKelvin = peakKelvin - ambientKelvin;
    if (!(initialExcessKelvin > 1.0e-3)) {
        return ambientKelvin;
    }
    const double elapsedSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(currentTimestamp, craterEdit.impactTimestamp));
    if (!(elapsedSeconds > 0.0) || !(craterEdit.radiativeCoolingRateCoefficient > 0.0)) {
        return peakKelvin;
    }
    const double initialInverseCube = 1.0 / (initialExcessKelvin * initialExcessKelvin * initialExcessKelvin);
    const double cooledExcessKelvin =
        std::cbrt(1.0 / (initialInverseCube + craterEdit.radiativeCoolingRateCoefficient * elapsedSeconds));
    return ambientKelvin + std::clamp(cooledExcessKelvin, 0.0, initialExcessKelvin);
}

[[nodiscard]] inline bool anyLiveBolideCraterVisiblyIncandescent(
    const LiveBolideCraterLedger* ledger, const ExactBolideTimestamp& currentTimestamp) noexcept {
    if (!hasActiveLiveBolideCraters(ledger)) {
        return false;
    }
    for (const auto& craterEdit : ledger->craters) {
        if (evaluateBolideCraterFloorTemperatureKelvin(craterEdit, currentTimestamp) >=
            craterFloorVisibleIncandescenceThresholdKelvin) {
            return true;
        }
    }
    return false;
}

// Conservative O(N_craters) 2D circle-vs-AABB overlap test in the explorer's tangent chart coordinates.
[[nodiscard]] inline bool chartBoundsOverlapLiveBolideCraters(const LiveBolideCraterLedger& ledger,
                                                              const surfaceExplorer::SurfaceExplorer& explorer,
                                                              double radiusMeters, glm::dvec2 minimumChartMeters,
                                                              glm::dvec2 maximumChartMeters,
                                                              bool incandescentOnly = false) noexcept {
    for (const auto& craterEdit : ledger.craters) {
        if (!(craterEdit.outerBoundingRadiusMeters > 0.0)) {
            continue;
        }
        if (incandescentOnly && evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp) <
                                    craterFloorVisibleIncandescenceThresholdKelvin) {
            continue;
        }
        const glm::dvec3 centerUnit{craterEdit.preparedGeometry.centerDirection.coordinateX,
                                    craterEdit.preparedGeometry.centerDirection.coordinateY,
                                    craterEdit.preparedGeometry.centerDirection.coordinateZ};
        const double centerUpDot = glm::dot(centerUnit, explorer.up);
        if (centerUpDot <= 0.2) {
            continue;
        }
        const double scale = radiusMeters / centerUpDot;
        const glm::dvec2 craterCenterChart{
            glm::dot(centerUnit, explorer.east) * scale,
            glm::dot(centerUnit, explorer.south) * scale,
        };
        const double closestEast = std::clamp(craterCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
        const double closestSouth = std::clamp(craterCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
        const double deltaEast = craterCenterChart.x - closestEast;
        const double deltaSouth = craterCenterChart.y - closestSouth;
        const double boundingRadiusMeters = craterEdit.outerBoundingRadiusMeters * 1.08 + 2.0;
        if ((deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters)) {
            return true;
        }
    }
    return false;
}

// Returns conservative vertical elevation expansion [m] required for culling bounds when live bolide craters overlap.
[[nodiscard]] inline double computeLiveBolideCraterVerticalExpansionMeters(
    const LiveBolideCraterLedger& ledger, const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    double maximumExpansionMeters = 0.0;
    for (const auto& craterEdit : ledger.craters) {
        if (!(craterEdit.outerBoundingRadiusMeters > 0.0)) {
            continue;
        }
        const glm::dvec3 centerUnit{craterEdit.preparedGeometry.centerDirection.coordinateX,
                                    craterEdit.preparedGeometry.centerDirection.coordinateY,
                                    craterEdit.preparedGeometry.centerDirection.coordinateZ};
        const double centerUpDot = glm::dot(centerUnit, explorer.up);
        if (centerUpDot <= 0.2) {
            continue;
        }
        const double scale = radiusMeters / centerUpDot;
        const glm::dvec2 craterCenterChart{
            glm::dot(centerUnit, explorer.east) * scale,
            glm::dot(centerUnit, explorer.south) * scale,
        };
        const double closestEast = std::clamp(craterCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
        const double closestSouth = std::clamp(craterCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
        const double deltaEast = craterCenterChart.x - closestEast;
        const double deltaSouth = craterCenterChart.y - closestSouth;
        const double boundingRadiusMeters = craterEdit.outerBoundingRadiusMeters * 1.08 + 2.0;
        if ((deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters)) {
            const double reliefExtent = std::max(static_cast<double>(craterEdit.crater.excavationDepthMeters),
                                                 static_cast<double>(craterEdit.crater.rimHeightMeters)) +
                                        2.0;
            maximumExpansionMeters = std::max(maximumExpansionMeters, reliefExtent);
        }
    }
    return maximumExpansionMeters;
}

// Applies permanent Day-Time bolide crater excavation, oblique elliptical geometry, matte rock/iron albedo,
// and radiatively cooling incandescent floor temperature onto any sampled surface point.
[[nodiscard]] inline bool applyLiveBolideCraterLedgerOverlay(const LiveBolideCraterLedger& ledger,
                                                             glm::dvec3 surfaceDirection, double& elevationMetersInOut,
                                                             float& surfaceTemperatureKelvinInOut,
                                                             glm::vec3& matteAlbedoRgbInOut) noexcept {
    if (ledger.craters.empty()) {
        return false;
    }
    const core::Vector3Double queryDirection{surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    bool modified = false;

    for (const auto& craterEdit : ledger.craters) {
        const auto& geometry = craterEdit.preparedGeometry;
        const double normalDot = core::computeDotProduct(queryDirection, geometry.centerDirection);
        if (normalDot < craterEdit.minimumNormalDot) {
            continue;
        }
        double radialDistanceMeters = 0.0;
        const auto profile = simulation::crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
            craterEdit.crater, geometry, queryDirection, craterEdit.planetRadiusMeters, &radialDistanceMeters);
        if (profile.elevationDeltaMeters == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
            profile.brecciaDamageBoost == 0.0) {
            continue;
        }

        elevationMetersInOut += profile.elevationDeltaMeters;
        modified = true;

        // Compute elliptical normalized radius matching EvaluateImpactCraterProfile.hpp for floor glow & albedo.
        double ellipticalNormalizedRadius = radialDistanceMeters / std::max(geometry.rimRadiusMeters, 1.0e-6);
        if (geometry.isOblique) {
            const double rawAlong = core::computeDotProduct(queryDirection, geometry.downrangeAxis);
            const double rawCross = core::computeDotProduct(queryDirection, geometry.crossrangeAxis);
            const double projectedSine = std::hypot(rawAlong, rawCross);
            if (projectedSine > 1.0e-15) {
                const double scaleToMeters = radialDistanceMeters / projectedSine;
                const double normalizedAlong = (rawAlong * scaleToMeters) / geometry.semiMajorAxisMeters;
                const double normalizedCross = (rawCross * scaleToMeters) / geometry.semiMinorAxisMeters;
                ellipticalNormalizedRadius = std::hypot(normalizedAlong, normalizedCross);
            } else {
                ellipticalNormalizedRadius = 0.0;
            }
        }

        // Fresh shock-heated incandescent melt floor cooling smoothly over minutes via Stefan-Boltzmann radiation.
        if (ellipticalNormalizedRadius < 1.15) {
            const double centerFloorKelvin =
                evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp);
            const double ambientKelvin =
                std::max(craterEdit.ambientFloorTemperatureKelvin, static_cast<double>(surfaceTemperatureKelvinInOut));
            const double thermalRadialWeight =
                1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.45, 1.12, ellipticalNormalizedRadius);
            const double localTemperatureKelvin =
                ambientKelvin + thermalRadialWeight * std::max(0.0, centerFloorKelvin - ambientKelvin);
            surfaceTemperatureKelvinInOut =
                std::max(surfaceTemperatureKelvinInOut, static_cast<float>(localTemperatureKelvin));
        }

        // Strictly matte shock-quenched dark floor rock transitioning to freshly excavated ejecta/breccia.
        if (ellipticalNormalizedRadius < 0.96) {
            const float floorWeight = static_cast<float>(
                1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.62, 0.96, ellipticalNormalizedRadius));
            matteAlbedoRgbInOut = glm::mix(matteAlbedoRgbInOut, craterEdit.floorMatteAlbedoRgb, 0.88f * floorWeight);
        }
        if (profile.ejectaThicknessMeters > 0.0) {
            const float ejectaOpacity =
                static_cast<float>(-std::expm1(-std::min(profile.ejectaThicknessMeters / 0.85, 24.0)));
            matteAlbedoRgbInOut = glm::mix(matteAlbedoRgbInOut, craterEdit.ejectaMatteAlbedoRgb, 0.78f * ejectaOpacity);
        }
    }

    return modified;
}

} // namespace derivean::engine::surfaceBolides
