#pragma once

#include "column-tectonics/schema/CellDifferentiationCommitInputs.hpp"
#include "column-tectonics/schema/CellDifferentiationDelta.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/CrustalDifferentiationParameters.hpp"
#include "column-tectonics/schema/CrustalDifferentiationWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

struct MantleReferenceTemperatures {
    double meanMantleTemperatureKelvin = 1600.0;
    double mantleTemperatureStandardDeviationKelvin = 0.0;
    double ambientReferenceMantleTemperatureKelvin = 1600.0;
    double planetaryHydrationFraction = 1.0;
};

[[nodiscard]] MantleReferenceTemperatures computeMantleReferenceTemperatures(
    const planetColumns::PlanetColumns& columns, bool computeAmbientReference, bool computeHydrationFraction,
    CrustalDifferentiationWorkspace& workspace, core::WorkQueue* workQueue);

void evaluateCellRidgeAndDecompressionMagmatism(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                                const CrustalDifferentiationParameters& parameters,
                                                CrustalDifferentiationWorkspace& workspace,
                                                CellDifferentiationDelta& delta) noexcept;

void evaluateCellArcheanCratonNucleation(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                         const CrustalDifferentiationParameters& parameters,
                                         CrustalDifferentiationWorkspace& workspace,
                                         CellDifferentiationDelta& delta) noexcept;

void evaluateCellSubductionAndDelamination(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                           const CrustalDifferentiationParameters& parameters,
                                           CrustalDifferentiationWorkspace& workspace,
                                           CellDifferentiationDelta& delta) noexcept;

void routeCellSubductionArcMagma(const planetColumns::PlanetColumns& columns,
                                 const planetColumns::CompactColumnGridGeometry& compactGeometry, std::size_t cellIndex,
                                 CrustalDifferentiationWorkspace& workspace, CellDifferentiationDelta& delta) noexcept;

void computeIncomingArcLimiters(const planetColumns::PlanetColumns& columns,
                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                CrustalDifferentiationWorkspace& workspace, core::WorkQueue* workQueue);

struct CellDifferentiationCommitResult {
    double destroyedVegetationCarbonKilograms = 0.0;
    double recycledCarbonateCarbonDioxideKilograms = 0.0;
    double recycledEvaporiteSaltKilograms = 0.0;
    double recycledPoreFluidMassKilograms = 0.0;
    double returnedCarbonateCationToMantleKilograms = 0.0;
    double deltaVolatileInternalEnergyJoules = 0.0;
    planetColumns::SurfaceFluidAndSoluteExchange surfaceSoluteExchange{};
    double segregatedCoreIronMassKilograms = 0.0;
    double segregatedCoreIronEnergyJoules = 0.0;
};

void attenuateCellDifferentiationSurfaceOverlays(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                                 double resurfacingFraction) noexcept;

void applyCellDifferentiationStratigraphyMutations(planetColumns::PlanetColumns& columns, std::uint32_t selfCell,
                                                   double cellArea, double inverseArea,
                                                   const CellDifferentiationCommitInputs& commitInputs,
                                                   CellDifferentiationCommitResult& commitResult) noexcept;

[[nodiscard]] CellDifferentiationCommitResult commitCellDifferentiationColumnState(
    planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, const CellDifferentiationCommitInputs& commitInputs,
    double safeCationEnthalpyPerKilogram, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) noexcept;

void gatherAndCommitCrustalDifferentiationPass(planetColumns::PlanetColumns& columns,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               bool hasAnyActiveArc, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                               ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
                                               double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

} // namespace derivean::simulation::columnTectonics::detail
