#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Experiment 4 (Astra Chapter 9): Rifting & Inherited Suture Orientation Control.
// Compares (a) intact craton, (b) aligned inherited weak suture (D = 0.90 perpendicular to tension), and
// (c) misaligned/rotated suture (90 deg parallel to tension) under controlled moderate and strong extensional traction.
inline void runExperimentFourRiftingAndSutureOrientation(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Experiment 4 acquires L=2 -> L=4 hierarchy");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const core::Vector3Double continentCenter{1.0, 0.0, 0.0};
    constexpr double continentRadiusMeters = 2'200'000.0;
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    enum class SutureCase { Intact, AlignedPerpendicularToTension, MisalignedParallelToTension };

    struct RiftOutcome {
        double transverseCenterMeanStrain = 0.0;
        double transverseCenterMinimumFelsicMeters = 32000.0;
        double transverseCenterMaximumDamage = 0.0;
        double totalAccretedBasaltMassKilograms = 0.0;
    };

    const auto runRiftCase = [&](SutureCase sutureCase, double extensionalSpeedMetersPerYear, std::uint32_t stepCount) {
        auto state = makeControlledSurfaceState(surfaceGrid, 2U, defaultPlanetRadiusMeters);
        state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 7000.0F);
        state.thermalLithosphereThicknessMeters.assign(cellCount, 60000.0F);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double arcMeters =
                computeGreatCircleDistanceMeters(direction, continentCenter, defaultPlanetRadiusMeters);
            if (arcMeters <= continentRadiusMeters) {
                state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 32000.0F;
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 8000.0F;
                state.depletedMantleKeelThicknessMeters[cellIndex] = 60000.0F;
                if (sutureCase == SutureCase::AlignedPerpendicularToTension && std::abs(direction.coordinateY) < 0.08) {
                    state.plasticDamage[cellIndex] = 0.90F;
                } else if (sutureCase == SutureCase::MisalignedParallelToTension &&
                           std::abs(direction.coordinateZ) < 0.08) {
                    state.plasticDamage[cellIndex] = 0.90F;
                }
            }
        }

        const double speedMetersPerSecond = extensionalSpeedMetersPerYear / chronology::secondsPerJulianYear;
        std::vector<core::Vector3Double> basalVelocities(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double hemisphereEnvelope = std::clamp(direction.coordinateX, 0.0, 1.0);
            const double speedCoordinateY =
                speedMetersPerSecond * hemisphereEnvelope * std::tanh(direction.coordinateY / 0.12);
            basalVelocities[cellIndex] = core::Vector3Double{0.0, speedCoordinateY, 0.0};
        }

        const double stepDurationSeconds = 3.0 * oneMillionYearsSeconds;
        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> asthenosphere(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1650.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const std::vector<double> unitKeelSurvival(cellCount, 1.0);

        RiftOutcome outcome{};
        for (std::uint32_t step = 0U; step < stepCount; ++step) {
            std::vector<double> thermalNegativeBuoyancy;
            const auto thinInputs =
                buildControlledThinShellInputs(surfaceGrid, lookup, state, stepDurationSeconds, basalVelocities, 1.5e7,
                                               2.0e22, 1.0e19, &thermalNegativeBuoyancy);
            const auto solved = crustalSurface::solveViscoPlasticPlateMotion(surfaceGrid, thinInputs,
                                                                             stepDurationSeconds, configuration, state);
            requireSimulationCondition(failures, solved.has_value(), "Experiment 4 plate solve succeeds");
            const crustalSurface::StratigraphyEvolutionInputs stratigraphyInputs{
                .surfaceGravityMetersPerSecondSquared = gravity,
                .lithosphereThicknessMeters = thinInputs.lithosphereThicknessMeters,
                .asthenosphereViscosityPascalSeconds = asthenosphere,
                .upperMantleTemperatureKelvin = mantleTemperature,
                .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                .dynamicTopographyMeters = zeroDynamic,
                .thermalNegativeBuoyancyMassPerSquareMeter = thermalNegativeBuoyancy,
                .localThermalKeelSurvivalFactors = unitKeelSurvival,
            };
            const auto summary = crustalSurface::evolveCrustalStratigraphy(
                surfaceGrid, *mapping, lookup, stratigraphyInputs, stepDurationSeconds, configuration, state);
            outcome.totalAccretedBasaltMassKilograms += summary.accretedRidgeBasaltMassKilograms;
        }

        double strainSum = 0.0;
        std::size_t transverseCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double arcMeters =
                computeGreatCircleDistanceMeters(direction, continentCenter, defaultPlanetRadiusMeters);
            const bool insideTransverseStrip =
                arcMeters <= 0.75 * continentRadiusMeters && std::abs(direction.coordinateY) < 0.08;
            const bool outsideParallelStrip = std::abs(direction.coordinateZ) > 0.10;
            if (insideTransverseStrip &&
                (sutureCase != SutureCase::MisalignedParallelToTension || outsideParallelStrip)) {
                strainSum += static_cast<double>(state.strainRateInvariantPerSecond[cellIndex]);
                outcome.transverseCenterMinimumFelsicMeters = std::min(
                    outcome.transverseCenterMinimumFelsicMeters,
                    static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]));
                outcome.transverseCenterMaximumDamage = std::max(outcome.transverseCenterMaximumDamage,
                                                                 static_cast<double>(state.plasticDamage[cellIndex]));
                ++transverseCount;
            }
        }
        outcome.transverseCenterMeanStrain =
            transverseCount > 0U ? (strainSum / static_cast<double>(transverseCount)) : 0.0;
        return outcome;
    };

    const auto intactOutcome = runRiftCase(SutureCase::Intact, 0.16, 6U);
    const auto alignedOutcome = runRiftCase(SutureCase::AlignedPerpendicularToTension, 0.16, 6U);
    const auto misalignedModerateOutcome = runRiftCase(SutureCase::MisalignedParallelToTension, 0.16, 6U);
    const auto misalignedStrongOutcome = runRiftCase(SutureCase::MisalignedParallelToTension, 0.65, 3U);

    if (currentTest.verbose) {
        std::printf(
            "[Exp 4 Rifting & Suture] strain(intact=%.3e aligned=%.3e misMod=%.3e misStrong=%.3e) | "
            "minFelsic(intact=%.0f aligned=%.0f m) | alignedAccretedBasalt=%.3e kg | "
            "misStrongTransverseDmg=%.3f\n",
            intactOutcome.transverseCenterMeanStrain, alignedOutcome.transverseCenterMeanStrain,
            misalignedModerateOutcome.transverseCenterMeanStrain, misalignedStrongOutcome.transverseCenterMeanStrain,
            intactOutcome.transverseCenterMinimumFelsicMeters, alignedOutcome.transverseCenterMinimumFelsicMeters,
            alignedOutcome.totalAccretedBasaltMassKilograms, misalignedStrongOutcome.transverseCenterMaximumDamage);
    }

    // Under exact Mohr-Coulomb Anderson normal-faulting ratio from EOS mu=0.60 (~0.321 vs former hardcoded 0.40),
    // removal of the cratonic 2.5x yield double-boost (CEB-17), and true continuum viscous dissipation 4*eta_eff*E^2
    // (CEB-22), the aligned inherited suture localizes > 1.35x mean strain (~1.42x) and ~4.9 km deeper rifting
    // (1.7 km vs 6.6 km felsic) while the misaligned suture remains < 0.70x of aligned strain at moderate tension.
    requireSimulationCondition(
        failures,
        alignedOutcome.transverseCenterMeanStrain > 1.35 * intactOutcome.transverseCenterMeanStrain &&
            alignedOutcome.transverseCenterMinimumFelsicMeters <
                intactOutcome.transverseCenterMinimumFelsicMeters - 2000.0 &&
            alignedOutcome.totalAccretedBasaltMassKilograms > 0.0 &&
            misalignedModerateOutcome.transverseCenterMeanStrain < 0.70 * alignedOutcome.transverseCenterMeanStrain &&
            misalignedStrongOutcome.transverseCenterMeanStrain >
                2.0 * misalignedModerateOutcome.transverseCenterMeanStrain &&
            misalignedStrongOutcome.transverseCenterMaximumDamage > 0.05,
        "Experiment 4: aligned inherited suture localizes narrow rifting, crustal thinning, and new oceanic basalt "
        "accretion, while misaligned suture stays stiffer at moderate tension yet still nucleates transverse strain "
        "under strong tension");
}

} // namespace derivean::simulation::test::continentCycle
