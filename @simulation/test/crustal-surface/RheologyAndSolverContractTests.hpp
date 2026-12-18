// Cohesive thin-shell rheology and Picard-PCG contract tests (600 lines): verifies Picard-0 convergence from zero
// velocity, log-linear fluidMobility blending, Mohr-Coulomb tension/compression yield asymmetry, unconditional
// fresh-rock divergence damage dilution, strict PopulateThinShellInputs locality + unified viscosity ratio cap, and
// 6-step Seed 42 L=3/L=5 SPD multigrid preconditioner consistency (zero negative r^T z and cached-vs-fresh parity).
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyContinuousRidgeDecompression.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/SolveConvectionPressure.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::test {
namespace detail {

[[nodiscard]] inline crustalSurface::CrustalSurfaceState makeUniformPlateTestState(std::uint32_t mantleLevel,
                                                                                   std::uint32_t surfaceLevel,
                                                                                   std::uint32_t cellCount,
                                                                                   double planetRadiusMeters) {
    crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceLevel;
    state.mantleSubdivisionLevel = mantleLevel;
    state.cellCount = cellCount;
    state.planetRadiusMeters = planetRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount,
                                                 layer == crustalSurface::basementLayerIndex ? 20000.0F : 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount,
                                                    static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    state.surfaceElevationMeters.assign(cellCount, 0.0F);
    state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    state.plasticDamage.assign(cellCount, 0.0F);
    state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    state.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0F);
    state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
    state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    return state;
}

[[nodiscard]] inline crustalSurface::ThinShellCellInputs makeUniformThinShellTestInputs(std::uint32_t cellCount) {
    crustalSurface::ThinShellCellInputs inputs{};
    inputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 2.0e14);
    inputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    inputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    inputs.lithosphereThicknessMeters.assign(cellCount, 50000.0);
    inputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
    inputs.intactYieldStressPascals.assign(cellCount, 5.0e7);
    inputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
    inputs.fluidMobilityFactors.assign(cellCount, 0.0);
    inputs.crustalThicknessMeters.assign(cellCount, 10000.0);
    inputs.crustalDensityKilogramsPerCubicMeter.assign(cellCount, 2900.0);
    inputs.upperMantleDensityKilogramsPerCubicMeter.assign(cellCount, 3300.0);
    inputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    inputs.thermalLithospherePotentialNewtonsPerMeter.assign(cellCount, 0.0);
    inputs.surfaceElevationMeters.assign(cellCount, 0.0);
    inputs.surfaceGravityMetersPerSecondSquared.assign(cellCount, 9.81);
    inputs.midLithosphereTemperatureKelvin.assign(cellCount, 750.0);
    return inputs;
}

inline void assignTriangleLocalVelocities(std::vector<double>& velocityInterleaved,
                                          const std::array<std::uint32_t, 3>& vertices,
                                          const crustalSurface::FlatChordTriangleFrame& frame,
                                          const std::array<double, 3>& localVelocityU,
                                          const std::array<double, 3>& localVelocityW) noexcept {
    std::fill(velocityInterleaved.begin(), velocityInterleaved.end(), 0.0);
    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
        const auto& matrix = frame.tangentProjectionMatrices[localVertex];
        const double determinant = matrix[0] * matrix[3] - matrix[1] * matrix[2];
        const double velocityEast =
            (matrix[3] * localVelocityU[localVertex] - matrix[1] * localVelocityW[localVertex]) / determinant;
        const double velocityNorth =
            (-matrix[2] * localVelocityU[localVertex] + matrix[0] * localVelocityW[localVertex]) / determinant;
        const std::uint32_t cell = vertices[localVertex];
        velocityInterleaved[2U * cell] = velocityEast;
        velocityInterleaved[2U * cell + 1U] = velocityNorth;
    }
}

} // namespace detail

inline void checkRheologyAndSolverContracts(int& failures) {
    constexpr double planetRadiusMeters = 6371000.0;
    const auto hierarchyLevelThree = sphericalMultigrid::acquireSphericalGridHierarchy(3U);
    requireSimulationCondition(failures, hierarchyLevelThree && !hierarchyLevelThree->gridsByLevel.empty(),
                               "Rheology contract tests acquire L=3 Voronoi grid");
    if (!hierarchyLevelThree || hierarchyLevelThree->gridsByLevel.empty()) {
        return;
    }
    const auto& gridLevelThree = *hierarchyLevelThree->gridsByLevel.back();
    const std::uint32_t cellCountThree = gridLevelThree.totalCellCount;
    const crustalSurface::CrustalSurfaceConfiguration defaultConfiguration{};

    // 1. Picard-0 fix: starting from velocity == 0 on a yielding shell does not exit prematurely on Picard 0
    //    and converges to the same yielded velocity as starting from a non-zero initial guess.
    {
        auto inputs = detail::makeUniformThinShellTestInputs(cellCountThree);
        const double forcingSpeed = 0.08 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCountThree; ++cell) {
            inputs.basalMantleVelocityEastMetersPerSecond[cell] =
                (gridLevelThree.cellDirections[cell].coordinateZ >= 0.0 ? 1.0 : -1.0) * forcingSpeed;
        }
        auto zeroGuessState = detail::makeUniformPlateTestState(1U, 3U, cellCountThree, planetRadiusMeters);
        auto seededGuessState = zeroGuessState;
        for (std::uint32_t cell = 0U; cell < cellCountThree; ++cell) {
            seededGuessState.plateVelocityEastMetersPerSecond[cell] =
                static_cast<float>(inputs.basalMantleVelocityEastMetersPerSecond[cell]);
        }
        auto tightenedConfiguration = defaultConfiguration;
        tightenedConfiguration.maximumPicardIterations = 16U;
        tightenedConfiguration.picardRelativeVelocityTolerance = 5.0e-3;

        const double stepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
        const auto zeroSummary = crustalSurface::solveViscoPlasticPlateMotion(gridLevelThree, inputs, stepSeconds,
                                                                              tightenedConfiguration, zeroGuessState);
        const auto seededSummary = crustalSurface::solveViscoPlasticPlateMotion(
            gridLevelThree, inputs, stepSeconds, tightenedConfiguration, seededGuessState);

        double differenceSquared = 0.0;
        double referenceSquared = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCountThree; ++cell) {
            const double deltaEast = static_cast<double>(zeroGuessState.plateVelocityEastMetersPerSecond[cell]) -
                                     static_cast<double>(seededGuessState.plateVelocityEastMetersPerSecond[cell]);
            const double deltaNorth = static_cast<double>(zeroGuessState.plateVelocityNorthMetersPerSecond[cell]) -
                                      static_cast<double>(seededGuessState.plateVelocityNorthMetersPerSecond[cell]);
            const double seedEast = static_cast<double>(seededGuessState.plateVelocityEastMetersPerSecond[cell]);
            const double seedNorth = static_cast<double>(seededGuessState.plateVelocityNorthMetersPerSecond[cell]);
            differenceSquared += deltaEast * deltaEast + deltaNorth * deltaNorth;
            referenceSquared += seedEast * seedEast + seedNorth * seedNorth;
        }
        const double relativeVelocityDifference =
            referenceSquared > 0.0 ? std::sqrt(differenceSquared / referenceSquared) : 1.0;

        requireSimulationCondition(
            failures,
            zeroSummary.has_value() && seededSummary.has_value() && zeroSummary->picardIterationsCompleted > 1U &&
                std::isfinite(zeroSummary->finalRelativeNonlinearResidual) &&
                zeroSummary->finalRelativeNonlinearResidual < 0.05 && relativeVelocityDifference < 0.03,
            "Picard-0 fix: zero initial velocity on yielding shell iterates past Picard 0 and matches non-zero seed");
    }

    // 2. Log-linear fluidMobility blending & 3. Mohr-Coulomb tension-vs-compression yield asymmetry.
    {
        auto inputs = detail::makeUniformThinShellTestInputs(cellCountThree);
        inputs.asthenosphereViscosityPascalSeconds.assign(cellCountThree, 1.0e19);
        inputs.intactCreepViscosityPascalSeconds.assign(cellCountThree, 1.0e23); // R = 1e4
        const std::vector<float> zeroDamage(cellCountThree, 0.0F);
        std::vector<double> zeroVelocity(static_cast<std::size_t>(cellCountThree) * 2U, 0.0);
        crustalSurface::ThinShellAssembledSystem system{};

        inputs.fluidMobilityFactors.assign(cellCountThree, 0.5);
        crustalSurface::evaluateThinShellTriangleRheology(gridLevelThree, planetRadiusMeters, inputs, zeroDamage,
                                                          zeroVelocity, defaultConfiguration, system);
        const double midpointRatio = system.triangleEffectiveViscositiesPascalSeconds[0] / 1.0e19;
        requireSimulationCondition(
            failures, std::abs(midpointRatio - 100.0) < 1.0e-6,
            "Log-linear fluidMobility blending gives eta/eta_a == 100 at m=0.5 for R=1e4 (not linear 5000.5)");

        std::size_t sampleTriangle = 0U;
        while (sampleTriangle < system.topology->triangleFrames.size() &&
               !system.topology->triangleFrames[sampleTriangle].valid) {
            ++sampleTriangle;
        }
        const auto& vertices = gridLevelThree.triangles[sampleTriangle].vertexIndices;
        const auto& frame = system.topology->triangleFrames[sampleTriangle];
        const double coordinateDeterminant = frame.gradientAlongAxisU[1] * frame.gradientAlongAxisW[2] -
                                             frame.gradientAlongAxisU[2] * frame.gradientAlongAxisW[1];
        const std::array<double, 3> localCoordinateU{0.0, frame.gradientAlongAxisW[2] / coordinateDeterminant,
                                                     -frame.gradientAlongAxisW[1] / coordinateDeterminant};
        const std::array<double, 3> localCoordinateW{0.0, -frame.gradientAlongAxisU[2] / coordinateDeterminant,
                                                     frame.gradientAlongAxisU[1] / coordinateDeterminant};

        inputs.fluidMobilityFactors.assign(cellCountThree, 0.0);
        inputs.asthenosphereViscosityPascalSeconds.assign(cellCountThree, 1.0e14);
        inputs.intactCreepViscosityPascalSeconds.assign(cellCountThree, 1.0e26);
        inputs.intactYieldStressPascals.assign(cellCountThree, 1.0e8);
        auto highContrastConfiguration = defaultConfiguration;
        highContrastConfiguration.maximumLithosphereToAsthenosphereViscosityRatio = 1.0e12;
        constexpr double prescribedStrainRate = 1.0e-13;

        const auto evaluateMode = [&](double scaleU, double scaleW) {
            std::array<double, 3> velocityU{};
            std::array<double, 3> velocityW{};
            for (std::size_t slot = 0U; slot < 3U; ++slot) {
                velocityU[slot] = scaleU * prescribedStrainRate * planetRadiusMeters * localCoordinateU[slot];
                velocityW[slot] = scaleW * prescribedStrainRate * planetRadiusMeters * localCoordinateW[slot];
            }
            detail::assignTriangleLocalVelocities(zeroVelocity, vertices, frame, velocityU, velocityW);
            crustalSurface::evaluateThinShellTriangleRheology(gridLevelThree, planetRadiusMeters, inputs, zeroDamage,
                                                              zeroVelocity, highContrastConfiguration, system);
            return std::pair<double, double>{
                system.triangleStrainRateInvariantsPerSecond[sampleTriangle],
                2.0 * system.triangleEffectiveViscositiesPascalSeconds[sampleTriangle] *
                    system.triangleStrainRateInvariantsPerSecond[sampleTriangle],
            };
        };

        const auto [extensionRate, extensionStress] = evaluateMode(1.0, 0.0);
        const auto [compressionRate, compressionStress] = evaluateMode(-1.0, 0.0);
        const auto [strikeSlipRate, strikeSlipStress] = evaluateMode(1.0, -1.0);
        const double extensionToCompressionRatio = extensionStress / std::max(compressionStress, 1.0);
        const double strikeSlipToCompressionRatio = strikeSlipStress / std::max(compressionStress, 1.0);
        const double expectedNormalSilicate = crustalSurface::computeAndersonNormalToThrustYieldRatio(0.60);
        const double expectedStrikeSlipSilicate = crustalSurface::computeAndersonStrikeSlipToThrustYieldRatio(0.60);

        // Verify local EOS friction mu controls Anderson ratios directly (e.g. metallic iron mu = 0.30).
        inputs.internalFrictionCoefficients.assign(cellCountThree, 0.30);
        const auto [ironExtensionRate, ironExtensionStress] = evaluateMode(1.0, 0.0);
        const auto [ironCompressionRate, ironCompressionStress] = evaluateMode(-1.0, 0.0);
        const auto [ironStrikeSlipRate, ironStrikeSlipStress] = evaluateMode(1.0, -1.0);
        const double ironExtensionRatio = ironExtensionStress / std::max(ironCompressionStress, 1.0);
        const double ironStrikeSlipRatio = ironStrikeSlipStress / std::max(ironCompressionStress, 1.0);
        const double expectedNormalIron = crustalSurface::computeAndersonNormalToThrustYieldRatio(0.30);
        const double expectedStrikeSlipIron = crustalSurface::computeAndersonStrikeSlipToThrustYieldRatio(0.30);

        requireSimulationCondition(
            failures,
            std::abs(extensionRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(compressionRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(strikeSlipRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(ironExtensionRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(ironCompressionRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(ironStrikeSlipRate - prescribedStrainRate) / prescribedStrainRate < 1.0e-9 &&
                std::abs(extensionToCompressionRatio - expectedNormalSilicate) < 2.0e-3 &&
                std::abs(strikeSlipToCompressionRatio - expectedStrikeSlipSilicate) < 2.0e-3 &&
                std::abs(ironExtensionRatio - expectedNormalIron) < 2.0e-3 &&
                std::abs(ironStrikeSlipRatio - expectedStrikeSlipIron) < 2.0e-3 &&
                ironExtensionRatio > extensionToCompressionRatio + 0.15,
            "CEB-17 Mohr-Coulomb Anderson ratios derive directly from local EOS friction mu across silicate "
            "(mu=0.60: normal=0.321, strike-slip=0.486) and metallic iron (mu=0.30: normal=0.554, strike-slip=0.713)");
    }

    // 4. Divergence damage-dilution mass balance (DeRivean_Krok1 §5): pure mechanical stretching over a cold mantle
    //    (0 m decompression basalt accreted) preserves material plasticDamage, while hot asthenospheric spreading
    //    accretes fresh decompression ridge basalt into lowerCrustLayerIndex and explicitly dilutes damage below 0.85.
    {
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(1U, 3U);
        const auto laws = thermodynamics::defaultComponentLaws();
        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        auto makeDivergingState = [&]() {
            auto state = detail::makeUniformPlateTestState(1U, 3U, cellCountThree, planetRadiusMeters);
            state.plasticDamage.assign(cellCountThree, 0.90F);
            const core::Vector3Double originDirection = gridLevelThree.cellDirections[0];
            const double outwardSpeed = 0.10 / chronology::secondsPerJulianYear;
            for (std::uint32_t cell = 0U; cell < cellCountThree; ++cell) {
                const core::Vector3Double offset =
                    core::subtractVectors(gridLevelThree.cellDirections[cell], originDirection);
                const core::Vector3Double tangent =
                    core::projectOntoTangentPlane(offset, gridLevelThree.cellDirections[cell]);
                const double tangentLength = core::computeVectorLength(tangent);
                if (tangentLength > 1.0e-9) {
                    const core::Vector3Double velocity = core::scaleVector(tangent, outwardSpeed / tangentLength);
                    state.plateVelocityEastMetersPerSecond[cell] =
                        static_cast<float>(core::computeDotProduct(velocity, gridLevelThree.cellEastTangents[cell]));
                    state.plateVelocityNorthMetersPerSecond[cell] =
                        static_cast<float>(core::computeDotProduct(velocity, gridLevelThree.cellNorthTangents[cell]));
                }
            }
            return state;
        };

        const std::vector<double> gravity(cellCountThree, 9.81);
        const std::vector<double> lithosphere(cellCountThree, 120000.0);
        const std::vector<double> asthenosphere(cellCountThree, 1.0e21);
        const std::vector<double> coldMantle(cellCountThree, 300.0);
        const std::vector<double> hotMantle(cellCountThree, 1650.0);
        const std::vector<double> mantleDensity(cellCountThree, 3300.0);
        const std::vector<double> zeroDynamic(cellCountThree, 0.0);

        auto coldDivergingState = makeDivergingState();
        const crustalSurface::StratigraphyEvolutionInputs coldInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = coldMantle,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const auto coldSummary = crustalSurface::evolveCrustalStratigraphy(gridLevelThree, *mapping, lookup, coldInputs,
                                                                           2.0e6 * chronology::secondsPerJulianYear,
                                                                           defaultConfiguration, coldDivergingState);

        auto hotDivergingState = makeDivergingState();
        hotDivergingState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0] = 2000.0F;
        const crustalSurface::StratigraphyEvolutionInputs hotInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = hotMantle,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const auto hotSummary = crustalSurface::evolveCrustalStratigraphy(gridLevelThree, *mapping, lookup, hotInputs,
                                                                          2.0e6 * chronology::secondsPerJulianYear,
                                                                          defaultConfiguration, hotDivergingState);
        const double hotLowerCrustAfter =
            static_cast<double>(hotDivergingState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0]);

        requireSimulationCondition(
            failures,
            coldSummary.accretedRidgeBasaltVolumeCubicMeters == 0.0 && coldDivergingState.plasticDamage[0] >= 0.89F &&
                hotSummary.accretedRidgeBasaltVolumeCubicMeters > 0.0 &&
                hotSummary.accretedRidgeBasaltMassKilograms > 0.0 && hotLowerCrustAfter > 2000.0 &&
                hotDivergingState.plasticDamage[0] < 0.85F && hotDivergingState.plasticDamage[0] >= 0.0F,
            "Divergence damage dilution is coupled strictly to newly accreted ridge basalt (cold 300 K divergence "
            "preserves D >= 0.89 with 0 m accretion; hot 1650 K spreading accretes basalt and dilutes D < 0.85)");
    }

    // 5. Strict locality: changing mantle temperature in the southern hemisphere causes exact 0.0 change in northern
    //    intactYieldStressPascals and intactCreepViscosityPascalSeconds.
    {
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 42U;
        planetConfiguration.subdivisionLevel = 2U;
        planetConfiguration.radialLayerCount = 8U;
        planetConfiguration.potentialTemperatureKelvin = 1650.0;
        auto initialized = planetInitialization::initializePlanet(planetConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "Locality test planet initializes");
        if (!initialized) {
            return;
        }
        const auto& fields = *initialized->matter->fields;
        const auto laws = thermodynamics::defaultComponentLaws();
        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const std::uint32_t mantleLevel = fields.grid->subdivisionLevel;
        const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
        const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
        const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
        const std::uint32_t columnCount = fields.grid->totalCellCount;
        const std::vector<double> coolSkins(columnCount, 270.0);
        auto surfaceState = crustalSurface::initializeCrustalSurface(fields, initialized->material, laws, coolSkins);
        requireSimulationCondition(failures, surfaceState.has_value(), "Locality test surface initializes");
        if (!surfaceState) {
            return;
        }
        surfaceState->layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(surfaceState->cellCount,
                                                                                        20000.0F);
        surfaceState->layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(
            surfaceState->cellCount, static_cast<std::uint8_t>(thermodynamics::felsicComponent));

        const std::vector<core::Vector3Double> zeroVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
        const std::vector<double> upperViscosity(columnCount, 1.0e19);
        const std::vector<double> shearThickness(columnCount, 1.0e5);
        const std::vector<double> conductiveThickness(columnCount, 6.0e4);
        const std::vector<double> columnYield(columnCount, 1.5e8);
        const std::vector<double> columnCreep(columnCount, 1.0e22);
        const std::vector<double> zeroMobility(columnCount, 0.0);
        const crustalSurface::MantleColumnCouplingInputs mantleInputs{
            .basalVelocitiesMetersPerSecond = zeroVelocities,
            .upperMantleViscositiesPascalSeconds = upperViscosity,
            .basalShearThicknessesMeters = shearThickness,
            .conductiveCrustThicknessesMeters = conductiveThickness,
            .intactYieldStressPascals = columnYield,
            .lithosphereCreepViscositiesPascalSeconds = columnCreep,
            .surfaceFluidMobilityFactors = zeroMobility,
            .columnRadiatingSurfaceTemperaturesKelvin = coolSkins,
        };

        crustalSurface::ThinShellCellInputs baselineInputs{};
        crustalSurface::ThinShellCellInputs perturbedInputs{};
        std::vector<double> unusedTemperatures;
        std::vector<double> unusedDensities;
        std::vector<double> unusedDynamic;
        std::vector<double> unusedLithosphere;
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, initialized->material, lookup,
                                                mantleInputs, *surfaceState, defaultConfiguration, baselineInputs,
                                                unusedTemperatures, unusedDensities, unusedDynamic, unusedLithosphere);

        auto perturbedStates = initialized->material;
        const std::uint32_t upperMantleLayer = fields.radialLayerCount - 2U;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            if (fields.grid->cellDirections[column].coordinateZ < 0.0) {
                const std::uint32_t mantleCell =
                    world::columnCellIndex(column, upperMantleLayer, fields.radialLayerCount);
                perturbedStates[mantleCell].temperatureKelvin += 400.0;
            }
        }
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, perturbedStates, lookup, mantleInputs,
                                                *surfaceState, defaultConfiguration, perturbedInputs,
                                                unusedTemperatures, unusedDensities, unusedDynamic, unusedLithosphere);

        double maximumNorthernYieldDelta = 0.0;
        double maximumNorthernCreepDelta = 0.0;
        std::uint32_t checkedNorthernCells = 0U;
        for (std::uint32_t cell = 0U; cell < surfaceGrid.totalCellCount; ++cell) {
            const auto& corners = mapping->barycentricMantleColumns[cell];
            const bool strictlyNorthern = fields.grid->cellDirections[corners[0]].coordinateZ > 0.0 &&
                                          fields.grid->cellDirections[corners[1]].coordinateZ > 0.0 &&
                                          fields.grid->cellDirections[corners[2]].coordinateZ > 0.0;
            if (!strictlyNorthern) {
                continue;
            }
            ++checkedNorthernCells;
            maximumNorthernYieldDelta =
                std::max(maximumNorthernYieldDelta, std::abs(perturbedInputs.intactYieldStressPascals[cell] -
                                                             baselineInputs.intactYieldStressPascals[cell]));
            maximumNorthernCreepDelta =
                std::max(maximumNorthernCreepDelta, std::abs(perturbedInputs.intactCreepViscosityPascalSeconds[cell] -
                                                             baselineInputs.intactCreepViscosityPascalSeconds[cell]));
        }
        requireSimulationCondition(
            failures, checkedNorthernCells > 0U && maximumNorthernYieldDelta == 0.0 && maximumNorthernCreepDelta == 0.0,
            "PopulateThinShellInputs locality: +400 K remote hemisphere perturbation produces exact 0.0 local delta");

        // Verify single unified viscosity ratio cap in CrustalSurfaceConfiguration controls PopulateThinShellInputs
        // directly without any hidden 1e4 shadow clamp.
        const std::vector<double> highColumnCreep(columnCount, 1.0e26);
        auto highCreepMantleInputs = mantleInputs;
        highCreepMantleInputs.lithosphereCreepViscositiesPascalSeconds = highColumnCreep;
        auto raisedCapConfiguration = defaultConfiguration;
        raisedCapConfiguration.maximumLithosphereToAsthenosphereViscosityRatio = 5.0e4;
        crustalSurface::ThinShellCellInputs raisedCapInputs{};
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, initialized->material, lookup,
                                                highCreepMantleInputs, *surfaceState, raisedCapConfiguration,
                                                raisedCapInputs, unusedTemperatures, unusedDensities, unusedDynamic,
                                                unusedLithosphere);
        const double maximumObservedRatio =
            *std::ranges::max_element(raisedCapInputs.intactCreepViscosityPascalSeconds) / 1.0e19;
        requireSimulationCondition(
            failures, std::abs(maximumObservedRatio - 5.0e4) < 1.0e-3,
            "Unified viscosity ratio cap: CrustalSurfaceConfiguration controls PopulateThinShellInputs with zero "
            "hidden 1e4 shadow clamp");

        // CEB-17: 2D mechanical lithosphere [0, H_lith] yield envelope is strictly invariant across 3D K-1 shell
        // thickness (halving or doubling K-1 radial thickness leaves intactYieldStressPascals bitwise identical),
        // responds physically to explicit pore-pressure ratio lambda, and avoids craton keel double-boost.
        auto fixedLithosphereSurface = *surfaceState;
        fixedLithosphereSurface.thermalLithosphereThicknessMeters.assign(surfaceGrid.totalCellCount, 65000.0F);
        fixedLithosphereSurface.depletedMantleKeelThicknessMeters.assign(surfaceGrid.totalCellCount, 0.0F);
        fixedLithosphereSurface.surfaceSkinTemperatureKelvin.assign(surfaceGrid.totalCellCount, 270.0F);

        world::MaterialFields thinShellFields = fields;
        world::MaterialFields thickShellFields = fields;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
            const double outerRadius = fields.outerRadiusMeters[surfaceCell];
            thinShellFields.innerRadiusMeters[surfaceCell] = outerRadius - 45000.0;
            thickShellFields.innerRadiusMeters[surfaceCell] = outerRadius - 190000.0;
        }
        crustalSurface::ThinShellCellInputs thinShellYieldInputs{};
        crustalSurface::ThinShellCellInputs thickShellYieldInputs{};
        crustalSurface::ThinShellCellInputs dryPoreYieldInputs{};
        auto dryConfiguration = defaultConfiguration;
        dryConfiguration.lithosphericPorePressureRatio = 0.0;
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, thinShellFields, initialized->material, lookup,
                                                mantleInputs, fixedLithosphereSurface, defaultConfiguration,
                                                thinShellYieldInputs, unusedTemperatures, unusedDensities,
                                                unusedDynamic, unusedLithosphere);
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, thickShellFields, initialized->material, lookup,
                                                mantleInputs, fixedLithosphereSurface, defaultConfiguration,
                                                thickShellYieldInputs, unusedTemperatures, unusedDensities,
                                                unusedDynamic, unusedLithosphere);
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, initialized->material, lookup,
                                                mantleInputs, fixedLithosphereSurface, dryConfiguration,
                                                dryPoreYieldInputs, unusedTemperatures, unusedDensities, unusedDynamic,
                                                unusedLithosphere);
        const bool resolutionIndependentYield =
            thinShellYieldInputs.intactYieldStressPascals == thickShellYieldInputs.intactYieldStressPascals;
        const double hydratedMeanYield = thinShellYieldInputs.intactYieldStressPascals[0];
        const double dryMeanYield = dryPoreYieldInputs.intactYieldStressPascals[0];
        requireSimulationCondition(
            failures, resolutionIndependentYield && hydratedMeanYield > 2.0e7 && dryMeanYield > 2.5 * hydratedMeanYield,
            "CEB-17: 2D [0, H_lith] yield envelope is bitwise independent of 3D K-1 shell thickness (45 km vs 190 km) "
            "and scales physically with explicit pore-pressure ratio lambda");
    }

    // 6. Seed 42 L=3/L=5 6-step SPD multigrid preconditioner regression (DeRivean_Krok1.md P1 #1):
    //    verifies zero negative r^T z breakdowns, consistent finite nonlinear residuals (no false 0-iter Picard exit),
    //    and matching velocity / subduction behavior between cached complete hierarchy and fresh per-Picard rebuild.
    {
        core::WorkQueue workQueue{4U};
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 42U;
        planetConfiguration.subdivisionLevel = 3U;
        auto initialized = planetInitialization::initializePlanet(planetConfiguration, {}, &workQueue);
        requireSimulationCondition(failures, initialized.has_value(), "Seed 42 L=3/L=5 solver regression initializes");
        if (!initialized) {
            return;
        }
        const auto laws = thermodynamics::defaultComponentLaws();
        const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
        const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
        const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
        const auto surfaceFlowConfiguration = surfaceFlow::makeDefaultPlanetSurfaceFlowConfiguration();

        auto fields = *initialized->matter->fields;
        auto states = initialized->material;
        const auto initialSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            fields, states, laws, time::ExactSeconds{0}, thermalConfiguration, &workQueue);
        auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkins);
        requireSimulationCondition(failures, surfaceInitialized.has_value(),
                                   "Seed 42 L=3/L=5 solver regression surface initializes");
        if (!surfaceInitialized) {
            return;
        }
        crustalSurface::CrustalSurfaceState surfaceState = std::move(*surfaceInitialized);
        std::optional<crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;

        const std::int64_t stepDurationSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
        const std::int64_t halfDurationSeconds = stepDurationSeconds / 2;
        const double stepSecondsDouble = static_cast<double>(stepDurationSeconds);
        bool allStepsPositiveDefinite = true;
        bool allStepsResidualWellBehaved = true;
        bool cachedMatchesFreshRebuild = true;
        bool observedFreshPreconditionerRebuild = false;

        for (std::uint32_t step = 1U; step <= 6U; ++step) {
            const std::int64_t beginSeconds = static_cast<std::int64_t>(step - 1U) * stepDurationSeconds;
            const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                                   time::ExactSeconds{halfDurationSeconds}};
            const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                      time::ExactSeconds{stepDurationSeconds}};
            const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                    time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

            auto thermalFirst = thermalEvolution::evolveThermalState(fields, states, firstHalf, laws,
                                                                     thermalConfiguration, {}, &workQueue);
            auto radialResult =
                thermalFirst
                    ? radialMechanics::evolveRadialMechanics(thermalFirst->fields, thermalFirst->states, fullInterval,
                                                             laws, radialConfiguration, {}, &workQueue)
                    : std::unexpected(std::string{"thermalFirst failed"});
            if (!radialResult) {
                allStepsPositiveDefinite = false;
                break;
            }

            // Build exact convective mantle stress inputs for this step and run paired cached-vs-fresh crustal solves
            // directly so CrustalSurfaceResult exposes residuals, rebuild counts, and SPD breakdown counts.
            const auto& stepFields = radialResult->fields;
            const auto& stepStates = radialResult->states;
            auto networkResult = mantleConvection::buildConvectionNetwork(
                stepFields, stepStates, laws, tectonicsConfiguration.convectionConfiguration, &workQueue);
            auto projectionResult =
                networkResult ? mantleConvection::solveConvectionPressureProjection(
                                    *networkResult, tectonicsConfiguration.convectionConfiguration, {}, &workQueue)
                              : std::unexpected(std::string{"network failed"});
            if (!networkResult || !projectionResult) {
                allStepsPositiveDefinite = false;
                break;
            }
            const auto& mantleGrid = *stepFields.grid;
            std::vector<double> edgeVelocities(mantleGrid.edges.size(), 0.0);
            for (std::size_t edgeIndex = 0U; edgeIndex < mantleGrid.edges.size(); ++edgeIndex) {
                const std::uint32_t faceIndex = networkResult->upperMantleLateralFaceByVoronoiEdge[edgeIndex];
                if (faceIndex < networkResult->faces.size()) {
                    const auto& face = networkResult->faces[faceIndex];
                    const double denominator = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
                    if (denominator > 0.0) {
                        edgeVelocities[edgeIndex] = face.projectedMassFluxKilogramsPerSecond / denominator;
                    }
                }
            }
            const std::vector<double> zeroHeatFlux(mantleGrid.totalCellCount, 0.0);
            auto stressResult = crustalTectonics::evaluateLithosphericStress(
                stepFields, stepStates, laws, edgeVelocities, networkResult->cellCreepingViscositiesPascalSeconds,
                zeroHeatFlux, tectonicsConfiguration, morphologyMemory ? &(*morphologyMemory) : nullptr, &workQueue);
            if (!stressResult) {
                allStepsPositiveDefinite = false;
                break;
            }
            const auto columnSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
                stepFields, stepStates, laws, fullInterval.beginSeconds + fullInterval.durationSeconds,
                thermalConfiguration, &workQueue);
            const crustalSurface::MantleColumnCouplingInputs stepMantleInputs{
                .basalVelocitiesMetersPerSecond = stressResult->basalVelocitiesMetersPerSecond,
                .upperMantleViscositiesPascalSeconds = stressResult->upperMantleViscositiesPascalSeconds,
                .basalShearThicknessesMeters = stressResult->basalShearThicknessesMeters,
                .conductiveCrustThicknessesMeters = stressResult->conductiveCrustThicknessesMeters,
                .intactYieldStressPascals = stressResult->intactYieldStressPascals,
                .lithosphereCreepViscositiesPascalSeconds = stressResult->lithosphereCreepViscositiesPascalSeconds,
                .surfaceFluidMobilityFactors = stressResult->surfaceFluidMobilityFactors,
                .columnRadiatingSurfaceTemperaturesKelvin = columnSkins,
            };

            auto cachedConfiguration = tectonicsConfiguration.crustalSurfaceConfiguration;
            cachedConfiguration.enableImpactBombardment = false;
            auto freshConfiguration = cachedConfiguration;
            freshConfiguration.preconditionerRebuildIterationThreshold = 0U;

            auto cachedSurface =
                crustalSurface::evolveCrustalSurface(stepFields, stepStates, laws, stepMantleInputs, stepSecondsDouble,
                                                     cachedConfiguration, &surfaceState, {}, &workQueue);
            auto freshSurface =
                crustalSurface::evolveCrustalSurface(stepFields, stepStates, laws, stepMantleInputs, stepSecondsDouble,
                                                     freshConfiguration, &surfaceState, {}, &workQueue);
            if (!cachedSurface || !freshSurface) {
                allStepsPositiveDefinite = false;
                break;
            }
            if (cachedSurface->nonPositivePreconditionerEventCount != 0U ||
                freshSurface->nonPositivePreconditionerEventCount != 0U || cachedSurface->solverFailed ||
                freshSurface->solverFailed) {
                allStepsPositiveDefinite = false;
            }
            if (!std::isfinite(cachedSurface->finalNonlinearResidual) ||
                cachedSurface->finalNonlinearResidual >= 0.25 || !std::isfinite(freshSurface->finalNonlinearResidual) ||
                freshSurface->finalNonlinearResidual >= 0.25) {
                allStepsResidualWellBehaved = false;
            }
            if (freshSurface->picardIterationsCompleted > 1U && freshSurface->preconditionerRebuildCount > 0U) {
                observedFreshPreconditionerRebuild = true;
            }

            double velocityDifferenceSquared = 0.0;
            double velocityReferenceSquared = 0.0;
            for (std::uint32_t cell = 0U; cell < cachedSurface->state.cellCount; ++cell) {
                const double deltaEast =
                    static_cast<double>(cachedSurface->state.plateVelocityEastMetersPerSecond[cell]) -
                    static_cast<double>(freshSurface->state.plateVelocityEastMetersPerSecond[cell]);
                const double deltaNorth =
                    static_cast<double>(cachedSurface->state.plateVelocityNorthMetersPerSecond[cell]) -
                    static_cast<double>(freshSurface->state.plateVelocityNorthMetersPerSecond[cell]);
                const double freshEast =
                    static_cast<double>(freshSurface->state.plateVelocityEastMetersPerSecond[cell]);
                const double freshNorth =
                    static_cast<double>(freshSurface->state.plateVelocityNorthMetersPerSecond[cell]);
                velocityDifferenceSquared += deltaEast * deltaEast + deltaNorth * deltaNorth;
                velocityReferenceSquared += freshEast * freshEast + freshNorth * freshNorth;
            }
            const double relativeVelocityDifference =
                velocityReferenceSquared > 0.0 ? std::sqrt(velocityDifferenceSquared / velocityReferenceSquared) : 0.0;
            if (relativeVelocityDifference > 0.03 ||
                std::abs(cachedSurface->finalNonlinearResidual - freshSurface->finalNonlinearResidual) > 0.05) {
                cachedMatchesFreshRebuild = false;
            }

            // Advance the full coupled planet state into the next step.
            auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
                stepFields, stepStates, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
                morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
            auto flowResult =
                tectonicsResult
                    ? surfaceFlow::evolvePlanetSurfaceFlow(tectonicsResult->fields, tectonicsResult->states,
                                                           fullInterval, laws, surfaceFlowConfiguration, {}, &workQueue)
                    : std::unexpected(std::string{"tectonics failed"});
            auto thermalSecond =
                flowResult ? thermalEvolution::evolveThermalState(flowResult->fields, flowResult->states, secondHalf,
                                                                  laws, thermalConfiguration, {}, &workQueue)
                           : std::unexpected(std::string{"flow failed"});
            if (!tectonicsResult || !flowResult || !thermalSecond) {
                allStepsPositiveDefinite = false;
                break;
            }
            fields = std::move(thermalSecond->fields);
            states = std::move(thermalSecond->states);
            surfaceState = std::move(tectonicsResult->crustalSurface);
            morphologyMemory = std::move(tectonicsResult->morphologyMemory);
        }

        requireSimulationCondition(
            failures,
            allStepsPositiveDefinite && allStepsResidualWellBehaved && cachedMatchesFreshRebuild &&
                observedFreshPreconditionerRebuild,
            "Seed 42 L=3/L=5 6-step SPD multigrid contract: zero negative r^T z breakdowns, well-behaved nonlinear "
            "residuals (< 0.25), and cached complete hierarchy matches fresh per-Picard rebuild (< 3% velocity delta)");
    }

    // 8. F04: Tighter Picard nonlinear plate solver convergence gate (<= 0.02 residual & active-triangle strain-rate
    //    convergence) with bounded deterministic cost and 1T == 4T bitwise parity.
    {
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                                   "F04 Picard test acquires L=4 hierarchy");
        if (hierarchy && !hierarchy->gridsByLevel.empty()) {
            const auto& grid = *hierarchy->gridsByLevel.back();
            const std::uint32_t cellCount = grid.totalCellCount;
            constexpr double planetRadiusMeters = 6.371e6;
            auto state = detail::makeUniformPlateTestState(2U, 4U, cellCount, planetRadiusMeters);
            auto inputs = detail::makeUniformThinShellTestInputs(cellCount);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double coordinateZ = grid.cellDirections[cell].coordinateZ;
                // Opposite hemispheric basal drag across a weak damaged equatorial shear belt drives strong yielding.
                inputs.basalMantleVelocityEastMetersPerSecond[cell] = coordinateZ >= 0.0 ? 2.5e-9 : -2.5e-9;
                if (std::abs(coordinateZ) < 0.22) {
                    state.plasticDamage[cell] = 0.75F;
                }
            }
            core::WorkQueue fourThreadQueue{4U};
            crustalSurface::CrustalSurfaceConfiguration defaultConfiguration{};
            auto stateDefaultSingle = state;
            auto stateDefaultFour = state;
            const double solveDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
            const auto defaultSummarySingle = crustalSurface::solveViscoPlasticPlateMotion(
                grid, inputs, solveDurationSeconds, defaultConfiguration, stateDefaultSingle, {}, nullptr);
            const auto defaultSummaryFour = crustalSurface::solveViscoPlasticPlateMotion(
                grid, inputs, solveDurationSeconds, defaultConfiguration, stateDefaultFour, {}, &fourThreadQueue);

            auto tightConfiguration = defaultConfiguration;
            tightConfiguration.picardRelativeVelocityTolerance = 5.0e-3;
            tightConfiguration.maximumPicardIterations = 24U;
            auto stateTight = state;
            const auto tightSummary = crustalSurface::solveViscoPlasticPlateMotion(
                grid, inputs, solveDurationSeconds, tightConfiguration, stateTight, {}, &fourThreadQueue);

            requireSimulationCondition(
                failures,
                defaultSummarySingle.has_value() && defaultSummaryFour.has_value() && tightSummary.has_value() &&
                    defaultSummarySingle->solverConverged && defaultSummarySingle->picardIterationsCompleted > 1U &&
                    defaultSummarySingle->maximumPlateSpeedMetersPerSecond > 0.0 &&
                    defaultSummarySingle->finalRelativeNonlinearResidual <= 0.02 &&
                    defaultSummarySingle->finalActiveTriangleStrainRateRelativeChange <= 0.04 &&
                    stateDefaultSingle == stateDefaultFour &&
                    defaultSummarySingle->finalRelativeNonlinearResidual ==
                        defaultSummaryFour->finalRelativeNonlinearResidual &&
                    tightSummary->solverConverged && tightSummary->finalRelativeNonlinearResidual <= 5.0e-3 &&
                    tightSummary->finalActiveTriangleStrainRateRelativeChange <= 1.0e-2,
                "F04 Picard solver enforces tight <= 0.02 nonlinear residual and active-triangle strain-rate "
                "convergence (and <= 5e-3 when tightened) with 1T == 4T bitwise determinism");
        }
    }

    // 9. F05a + F05b + F05d: Separate ridge-push vs slab-pull coupling factors, symmetric mechanical lithosphere
    //    thickness composition, and C1 cubic Hermite ramp in oceanic thermal-lid cooling.
    {
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                                   "F05a/b/d test acquires L=4 hierarchy");
        if (hierarchy && !hierarchy->gridsByLevel.empty()) {
            const auto& grid = *hierarchy->gridsByLevel.back();
            const std::uint32_t cellCount = grid.totalCellCount;
            constexpr double planetRadiusMeters = 6.371e6;

            // F05a: Independent ridgePushCouplingFactor vs slabPullCouplingFactor linear superposition.
            auto inputs = detail::makeUniformThinShellTestInputs(cellCount);
            // Zero crustal thickness so only ridge-push thermal potential and trench slab pull drive the RHS.
            inputs.crustalThicknessMeters.assign(cellCount, 0.0);
            inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0);
            inputs.subductedSlabPullDirectionEast.assign(cellCount, 0.0);
            inputs.subductedSlabPullDirectionNorth.assign(cellCount, 0.0);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const auto& direction = grid.cellDirections[cell];
                // Smooth ridge-push thermal potential gradient along Z and trench slab pull near X > 0.6.
                inputs.thermalLithospherePotentialNewtonsPerMeter[cell] = 2.0e12 * (0.5 + 0.5 * direction.coordinateZ);
                if (direction.coordinateX > 0.60) {
                    inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cell] = 8.0e5;
                    inputs.subductedSlabPullDirectionEast[cell] = 1.0;
                    inputs.subductedSlabPullDirectionNorth[cell] = 0.0;
                }
            }
            const std::vector<float> zeroDamage(cellCount, 0.0F);
            const std::vector<double> zeroVelocity(static_cast<std::size_t>(cellCount) * 2U, 0.0);
            const auto assembleRightHandSideForFactors = [&](double ridgeFactor, double slabFactor) {
                crustalSurface::CrustalSurfaceConfiguration configuration{};
                configuration.ridgePushCouplingFactor = ridgeFactor;
                configuration.slabPullCouplingFactor = slabFactor;
                crustalSurface::ThinShellAssembledSystem system{};
                crustalSurface::evaluateThinShellTriangleRheology(grid, planetRadiusMeters, inputs, zeroDamage,
                                                                  zeroVelocity, configuration, system, nullptr);
                crustalSurface::assembleThinShellPlateSystem(grid, planetRadiusMeters, inputs, configuration, true,
                                                             system, nullptr);
                return system.rightHandSideNewtons;
            };
            const auto rightHandSideBoth = assembleRightHandSideForFactors(1.0, 0.85);
            const auto rightHandSideRidgeOnly = assembleRightHandSideForFactors(1.0, 0.0);
            const auto rightHandSideSlabOnly = assembleRightHandSideForFactors(0.0, 0.85);
            const auto rightHandSideZero = assembleRightHandSideForFactors(0.0, 0.0);

            double maximumBothMagnitude = 0.0;
            double maximumRidgeMagnitude = 0.0;
            double maximumSlabMagnitude = 0.0;
            double maximumZeroMagnitude = 0.0;
            double maximumSuperpositionDifference = 0.0;
            for (std::size_t index = 0U; index < rightHandSideBoth.size(); ++index) {
                maximumBothMagnitude = std::max(maximumBothMagnitude, std::abs(rightHandSideBoth[index]));
                maximumRidgeMagnitude = std::max(maximumRidgeMagnitude, std::abs(rightHandSideRidgeOnly[index]));
                maximumSlabMagnitude = std::max(maximumSlabMagnitude, std::abs(rightHandSideSlabOnly[index]));
                maximumZeroMagnitude = std::max(maximumZeroMagnitude, std::abs(rightHandSideZero[index]));
                maximumSuperpositionDifference =
                    std::max(maximumSuperpositionDifference,
                             std::abs(rightHandSideBoth[index] -
                                      (rightHandSideRidgeOnly[index] + rightHandSideSlabOnly[index])));
            }
            const double superpositionRelativeError =
                maximumSuperpositionDifference / std::max(maximumBothMagnitude, 1.0);
            requireSimulationCondition(
                failures,
                maximumRidgeMagnitude > 1.0e10 && maximumSlabMagnitude > 1.0e10 && maximumZeroMagnitude == 0.0 &&
                    superpositionRelativeError < 1.0e-13,
                "F05a: ridgePushCouplingFactor and slabPullCouplingFactor decouple cleanly with exact linear "
                "superposition (<1e-13) and zero cross-leakage");

            // F05b: Symmetric mechanical lithosphere thickness helper (thinning from 80 km -> 15 km is never locked).
            const double floorMeters =
                crustalSurface::computeMechanicalLithosphereNonThermalFloorMeters(7000.0, 0.0, 0.0, 1.0, 0.0);
            const double thickMeters =
                crustalSurface::composeEffectiveMechanicalLithosphereThicknessMeters(80000.0, 0.0, floorMeters);
            const double thinnedMeters =
                crustalSurface::composeEffectiveMechanicalLithosphereThicknessMeters(15000.0, 0.0, floorMeters);
            const double rethickenedMeters =
                crustalSurface::composeEffectiveMechanicalLithosphereThicknessMeters(80000.0, 0.0, floorMeters);
            requireSimulationCondition(
                failures,
                floorMeters == 10000.0 && thickMeters == 80000.0 && thinnedMeters == 15000.0 &&
                    rethickenedMeters == thickMeters,
                "F05b: unified mechanical lithosphere thickness helper responds symmetrically to both thickening "
                "and thinning without history-dependent std::max locking");

            // F05d: C1 cubic Hermite ramp in advanceOceanicThermalLithosphereCooling eliminates the solidCoherence=0.5
            // step discontinuity while preserving exact 1*dt == 2*(dt/2) semigroup invariance and solid/molten limits.
            constexpr double initialThicknessMeters = 40000.0;
            const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
            const std::array<double, 7> testCoherences{0.0, 0.35, 0.49999, 0.50000, 0.50001, 0.65, 1.0};
            const std::uint32_t sampleCount = static_cast<std::uint32_t>(testCoherences.size());
            std::vector<double> testMobilities(sampleCount, 0.0);
            for (std::uint32_t index = 0U; index < sampleCount; ++index) {
                testMobilities[index] = 1.0 - testCoherences[index];
            }
            std::vector<float> singleStepTwoMillionYears(sampleCount, static_cast<float>(initialThicknessMeters));
            crustalSurface::advanceOceanicThermalLithosphereCooling(
                sampleCount, testMobilities, 2.0 * oneMillionYearsSeconds, singleStepTwoMillionYears, nullptr);
            std::vector<float> twoStepsOneMillionYears(sampleCount, static_cast<float>(initialThicknessMeters));
            crustalSurface::advanceOceanicThermalLithosphereCooling(sampleCount, testMobilities, oneMillionYearsSeconds,
                                                                    twoStepsOneMillionYears, nullptr);
            crustalSurface::advanceOceanicThermalLithosphereCooling(sampleCount, testMobilities, oneMillionYearsSeconds,
                                                                    twoStepsOneMillionYears, nullptr);

            const double stepJumpAcrossHalf = std::abs(static_cast<double>(singleStepTwoMillionYears[3]) -
                                                       static_cast<double>(singleStepTwoMillionYears[2]));
            double maximumSemigroupErrorMeters = 0.0;
            bool strictlyMonotoneInCoherence = true;
            for (std::uint32_t index = 0U; index < sampleCount; ++index) {
                maximumSemigroupErrorMeters = std::max(maximumSemigroupErrorMeters,
                                                       std::abs(static_cast<double>(singleStepTwoMillionYears[index]) -
                                                                static_cast<double>(twoStepsOneMillionYears[index])));
                if (index > 0U && singleStepTwoMillionYears[index] + 1.0e-3F < singleStepTwoMillionYears[index - 1U]) {
                    strictlyMonotoneInCoherence = false;
                }
            }
            const auto exactSolidCoolingThicknessMeters = [&](double coherence) noexcept {
                constexpr double diffusivity = 4.0 / (3300.0 * 1200.0);
                constexpr double asymptoticThickness = 95000.0;
                const double baseRate = (4.0 * diffusivity) / (asymptoticThickness * asymptoticThickness);
                const double equilibrium = asymptoticThickness * coherence;
                const double equilibriumSquared = equilibrium * equilibrium;
                const double currentSquared = initialThicknessMeters * initialThicknessMeters;
                const double decay = std::exp(-(baseRate * coherence) * (2.0 * oneMillionYearsSeconds));
                return std::sqrt(std::max(0.0, equilibriumSquared + (currentSquared - equilibriumSquared) * decay));
            };
            const double solidRampEdgeErrorMeters =
                std::abs(static_cast<double>(singleStepTwoMillionYears[5]) - exactSolidCoolingThicknessMeters(0.65));
            const double fullSolidErrorMeters =
                std::abs(static_cast<double>(singleStepTwoMillionYears[6]) - exactSolidCoolingThicknessMeters(1.0));
            requireSimulationCondition(
                failures,
                stepJumpAcrossHalf < 10.0 && maximumSemigroupErrorMeters < 0.05 && strictlyMonotoneInCoherence &&
                    solidRampEdgeErrorMeters < 0.1 && fullSolidErrorMeters < 0.1 &&
                    singleStepTwoMillionYears[0] < singleStepTwoMillionYears[3] &&
                    singleStepTwoMillionYears[3] < singleStepTwoMillionYears[6],
                "F05d: C1 Hermite ramp removes solidCoherence=0.5 cliff (<10 m jump vs 32.9 km), preserves "
                "1*(2 Myr) == 2*(1 Myr) semigroup invariance (<0.05 m), and matches exact solid/molten limits");
        }
    }
}

} // namespace derivean::simulation::test
