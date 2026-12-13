#include "relief-profile/fn/ReliefProfile.hpp"

#include "free-surface/fn/FreeSurface.hpp"
#include "isostasy/fn/Isostasy.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "relief-profile/fn/ReliefTransfers.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <cmath>

namespace derivean::simulation::planet {
namespace {

constexpr auto compensationBoundary = referenceRadiiMeters.size() - 4;

std::optional<double> pressureAtInterfaces(const IsostaticProfile& reference, double base, double height) {
    if (!resolvedRelief(reference, {.basalDisplacementMeters = base, .heightMeters = height})) {
        return {};
    }
    return compensationPressurePascals(reference, base, height);
}

// Only the selected profile inspects markers. Intrusions and liquid at the lip
// both entered the same upper stock during this interval.
bool matchesMagmaPaths(const MantleFlow& flow, std::uint32_t cell, world::QuantityCount expected) {
    world::QuantityCount extracted{};
    for (const auto& path : flow.magmaPaths) {
        const auto mass = path.transfer.extracted.mass;
        if (path.cellIndex == cell && (mass < 0 || __builtin_add_overflow(extracted, mass, &extracted))) {
            return false;
        }
    }
    return extracted == expected;
}

std::optional<ReliefChange> reliefChange(const IsostaticProfile& reference, const MantleNetwork& network,
                                         const MantleFlow& flow, const world::WorldGrid& grid, std::uint32_t cell) {
    const auto transfers = reliefTransfers(network, flow, grid.totalCellCount, cell);
    if (!transfers || !matchesMagmaPaths(flow, cell, transfers->magmaMassGainCounts)) {
        return {};
    }
    const double openingHeight = flow.openingHeightsMeters[cell];
    const double openingBase = flow.openingBasalDisplacementsMeters[cell];
    const auto openingPressure = pressureAtInterfaces(reference, openingBase, openingHeight);
    if (!openingPressure) {
        return {};
    }
    const double surfaceGain = world::massKilograms({.mass = transfers->surfaceMassGainCounts});
    const double basalGain = world::massKilograms({.mass = transfers->basalMassGainCounts});
    // Attribute both accepted volumes at fixed solid angle. Use the intermediate surface area
    // for the second contribution. Subtracting rounded heights could erase a small transfer.
    const auto rise = [&](double height, double density, double kilograms) {
        const double radius = reference.surfaceRadiusMeters + height;
        const double ratio = radius / reference.surfaceRadiusMeters;
        return surfaceHeightMeters(radius, grid.cellAreasSquareMeters[cell] * ratio * ratio, density, kilograms);
    };
    const auto surfaceRise = rise(openingHeight, reference.surfaceDensityKilogramsPerCubicMeter, surfaceGain);
    if (!surfaceRise) {
        return {};
    }
    const auto basalRise = rise(openingHeight + *surfaceRise, reference.basalDensityKilogramsPerCubicMeter, basalGain);
    if (!basalRise) {
        return {};
    }
    // Exclude the radial transfer and the sheet return before projecting either
    // lateral pressure adjustment to kilograms. Both paired processes move equal
    // masses between stocks. Apply each as a single volume contrast.
    world::QuantityCount upperAdjustment{}, compensation{};
    if (__builtin_sub_overflow(transfers->surfaceMassGainCounts, transfers->magmaMassGainCounts, &upperAdjustment) ||
        __builtin_add_overflow(transfers->basalMassGainCounts, transfers->magmaMassGainCounts, &compensation) ||
        __builtin_sub_overflow(upperAdjustment, transfers->sheetMassGainCounts, &upperAdjustment) ||
        __builtin_add_overflow(compensation, transfers->sheetMassGainCounts, &compensation)) {
        return {};
    }
    const double upperDensity = reference.surfaceDensityKilogramsPerCubicMeter;
    const double lowerDensity = reference.basalDensityKilogramsPerCubicMeter;
    const double contrast = (lowerDensity - upperDensity) / lowerDensity;
    const double sheetMass = world::massKilograms({.mass = transfers->sheetMassGainCounts});
    const auto sheetRise = rise(openingHeight, upperDensity, sheetMass * contrast);
    if (!sheetRise) {
        return {};
    }
    const double afterSheet = openingHeight + *sheetRise;
    const auto adjustmentRise = rise(afterSheet, upperDensity, world::massKilograms({.mass = upperAdjustment}));
    if (!adjustmentRise) {
        return {};
    }
    const auto compensationRise =
        rise(afterSheet + *adjustmentRise, lowerDensity, world::massKilograms({.mass = compensation}));
    if (!compensationRise) {
        return {};
    }
    const double magmaMass = world::massKilograms({.mass = transfers->magmaMassGainCounts});
    const auto magmaRise = rise(afterSheet + *adjustmentRise + *compensationRise, upperDensity, magmaMass * contrast);
    if (!magmaRise) {
        return {};
    }
    return ReliefChange{.durationSeconds = flow.durationSeconds,
                        .openingSurfaceHeightMeters = openingHeight,
                        .openingBasalDisplacementMeters = openingBase,
                        .openingPressureAnomalyPascals = *openingPressure,
                        .openingDynamicSupportMeters = flow.openingDynamicSupportMeters[cell],
                        .openingUpperSupportMeters = flow.openingUpperSupportMeters[cell],
                        .surfaceMassGainKilograms = surfaceGain,
                        .basalMassGainKilograms = basalGain,
                        .magmaMassGainKilograms = magmaMass,
                        .surfaceHeightGainMeters = *surfaceRise,
                        .basalHeightGainMeters = *basalRise,
                        .sheetHeightGainMeters = *sheetRise,
                        .upperAdjustmentHeightGainMeters = *adjustmentRise,
                        .compensationHeightGainMeters = *compensationRise,
                        .magmaHeightGainMeters = *magmaRise,
                        .upperAdjustmentMassGainCounts = upperAdjustment,
                        .compensationMassGainCounts = compensation,
                        .sheetMassGainCounts = transfers->sheetMassGainCounts,
                        .magmaMassGainCounts = transfers->magmaMassGainCounts,
                        .surfaceMassGainCounts = transfers->surfaceMassGainCounts,
                        .basalMassGainCounts = transfers->basalMassGainCounts};
}

} // namespace

std::optional<ReliefProfile> reliefProfile(const PlanetMaterials& materials, std::uint32_t cell) {
    if (!materials.inventory || !materials.inventory->grid || !materials.network) {
        return {};
    }
    const auto& inventory = *materials.inventory;
    const auto& network = *materials.network;
    const auto& grid = *inventory.grid;
    const auto width = grid.totalCellCount;
    const bool initial = !materials.mantleFlow && inventory.surfaceDisplacementsMeters.empty();
    const auto shifts = initial ? 0u : width;
    if (cell >= width || grid.panelWidth > world::planetPanelWidth ||
        width != world::surfaceCellCount(grid.panelWidth) || !assembly::referenceGeometry(grid) ||
        grid.outerRadiusMeters != referenceRadiiMeters.back() || grid.cellAreasSquareMeters.size() != width ||
        network.referenceSurfaceMassCounts.size() != width || network.referenceBasalMassCounts.size() != width ||
        network.referenceSurfaceMassCounts[cell] <= 0 || network.referenceBasalMassCounts[cell] <= 0 ||
        inventory.basalDisplacementsMeters.size() != shifts || inventory.surfaceDisplacementsMeters.size() != shifts) {
        return {};
    }
    const auto reference = referenceIsostasy(grid, network);
    const double height = world::surfaceDisplacementMeters(inventory, cell);
    const double base = initial ? 0. : inventory.basalDisplacementsMeters[cell];
    const auto pressure = pressureAtInterfaces(reference, base, height);
    if (!pressure) {
        return {};
    }

    // Hemingway & Matsuyama (2017), equation 9. Recover only the upper stock's volume
    // anomaly from the two published interfaces, without paging in any material blocks.
    const double area = grid.cellAreasSquareMeters[cell];
    const double radius = reference.surfaceRadiusMeters;
    const double angle = area / (radius * radius);
    const auto sweptVolume = [angle](double boundary, double displacement) {
        return world::integratedVolumeCubicMeters(angle, boundary, boundary + displacement, displacement);
    };
    const double volume = sweptVolume(radius, height) - sweptVolume(reference.basalRadiusMeters, base);
    const double density = reference.surfaceDensityKilogramsPerCubicMeter;
    const auto uncompensated = surfaceHeightMeters(radius, area, density, density * volume);
    if (!uncompensated) {
        return {};
    }

    ReliefProfile result{.surfaceHeightMeters = height,
                         .basalDisplacementMeters = base,
                         .thicknessMeters = (radius - reference.basalRadiusMeters) + (height - base),
                         .surfaceDensityKilogramsPerCubicMeter = density,
                         .basalDensityKilogramsPerCubicMeter = reference.basalDensityKilogramsPerCubicMeter,
                         .compensationRadiusMeters = grid.sphericalRadiiMeters[compensationBoundary],
                         .pressureAnomalyPascals = *pressure,
                         .uncompensatedHeightMeters = *uncompensated,
                         .change = {}};
    if (materials.mantleFlow) {
        result.change = reliefChange(reference, network, *materials.mantleFlow, grid, cell);
        if (!result.change) {
            return {};
        }
    }
    return result;
}

} // namespace derivean::simulation::planet
