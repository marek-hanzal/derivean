#include "thermal-evolution/fn/ComputeContinentalThermalBlanketing.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t maximumIndexedComponentKey = 64U;
// Smoothly ramp continental thermal blanketing from nascent continents (5 km onset) up to mature cratonic
// shields (22 km full blanketing; Gurnis 1988; Coltice et al. 2007; Lenardic et al. 2011; Jordan 1978): a mature
// 30-35 km felsic continent + depleted tectosphere keel adds ~110-140 km equivalent conductive resistance
// (~3-3.8x oceanic heat-loss resistance, matching Earth ~25 mW/m^2 continental Moho flux vs ~85 mW/m^2 oceanic)
// so parked continents warm their sub-continental mantle without overheating the whole planet.
constexpr double blanketingOnsetCrustThicknessMeters = 5000.0;
constexpr double blanketingMatureCrustThicknessMeters = 22000.0;
constexpr double continentalTectosphereResistanceAmplification = 2.5;
constexpr double maximumBlanketingResistanceMeters = 75000.0;

} // namespace

double computeContinentalBlanketingResistanceMeters(double buoyantCrustThicknessMeters) noexcept {
    if (!(buoyantCrustThicknessMeters > blanketingOnsetCrustThicknessMeters) ||
        !std::isfinite(buoyantCrustThicknessMeters)) {
        return 0.0;
    }
    const double rawProgress =
        std::clamp((buoyantCrustThicknessMeters - blanketingOnsetCrustThicknessMeters) /
                       (blanketingMatureCrustThicknessMeters - blanketingOnsetCrustThicknessMeters),
                   0.0, 1.0);
    const double smoothWeight = rawProgress * rawProgress * (3.0 - 2.0 * rawProgress);
    const double rawResistance = smoothWeight * continentalTectosphereResistanceAmplification *
                                 (buoyantCrustThicknessMeters - blanketingOnsetCrustThicknessMeters);
    return std::clamp(rawResistance, 0.0, maximumBlanketingResistanceMeters);
}

std::vector<double> computeColumnContinentalBlanketingThicknessMeters(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> explicitColumnContinentalCrustThicknessMeters, core::WorkQueue* workQueue) {
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return {};
    }
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    std::vector<double> blanketingMeters(columnCount, 0.0);

    if (explicitColumnContinentalCrustThicknessMeters.size() == columnCount) {
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            blanketingMeters[columnIndex] = computeContinentalBlanketingResistanceMeters(
                explicitColumnContinentalCrustThicknessMeters[columnIndex]);
        }
        return blanketingMeters;
    }

    // Identify buoyant differentiated continental endmembers strictly from EOS metadata (non-volatile, lighter than
    // dominant silicate mantle basement, with no further partial-melt or high-pressure densification product).
    double referenceMantleDensity = 3300.0;
    for (const auto& law : laws) {
        if (law.equationOfState.partialMeltProductComponent != 0U &&
            law.equationOfState.metamorphicProductComponent == 0U) {
            referenceMantleDensity =
                std::max(referenceMantleDensity, law.equationOfState.referenceDensityKilogramsPerCubicMeter);
        }
    }
    std::array<double, maximumIndexedComponentKey> buoyantInverseDensityByKey{};
    bool anyBuoyantSpecies = false;
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (law.component < maximumIndexedComponentKey && equation.referenceDensityKilogramsPerCubicMeter > 0.0 &&
            equation.referenceDensityKilogramsPerCubicMeter < referenceMantleDensity &&
            equation.volatileCondensationTemperatureKelvin <= 0.0 && equation.partialMeltProductComponent == 0U &&
            equation.metamorphicProductComponent == 0U) {
            buoyantInverseDensityByKey[law.component] = 1.0 / equation.referenceDensityKilogramsPerCubicMeter;
            anyBuoyantSpecies = true;
        }
    }
    if (!anyBuoyantSpecies) {
        return blanketingMeters;
    }

    constexpr std::uint32_t columnChunkSize = 512U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    const auto processChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + columnChunkSize, columnCount));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
            const double outerRadius = fields.outerRadiusMeters[surfaceCell];
            const double surfaceArea =
                world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], outerRadius);
            if (!(surfaceArea > 0.0)) {
                continue;
            }
            double buoyantVolumeCubicMeters = 0.0;
            for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
                if (entry.kilograms > 0.0 && entry.component < maximumIndexedComponentKey) {
                    const double inverseDensity = buoyantInverseDensityByKey[entry.component];
                    if (inverseDensity > 0.0) {
                        buoyantVolumeCubicMeters += entry.kilograms * inverseDensity;
                    }
                }
            }
            if (buoyantVolumeCubicMeters > 0.0) {
                blanketingMeters[columnIndex] =
                    computeContinentalBlanketingResistanceMeters(buoyantVolumeCubicMeters / surfaceArea);
            }
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }
    return blanketingMeters;
}

} // namespace derivean::simulation::thermalEvolution
