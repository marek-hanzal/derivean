#include "isostasy/fn/Isostasy.hpp"

#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool validProfile(const IsostaticProfile& profile) {
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    return profile.basalRadiusMeters > 0. && profile.basalRadiusMeters < profile.surfaceRadiusMeters &&
           std::isfinite(profile.surfaceRadiusMeters) && positive(profile.surfaceDensityKilogramsPerCubicMeter) &&
           positive(profile.basalDensityKilogramsPerCubicMeter) &&
           positive(profile.surfaceGravityMetersPerSecondSquared) &&
           positive(profile.basalGravityMetersPerSecondSquared);
}

// For fixed solid angle, (1 + displacement / radius)^3 = 1 + 3 volume / (area radius).
// Factor the difference of cubes so displacements survive below one radius rounding unit.
// Only the diagnostic needs the uncompensated height. Its domain still constrains every restore.
bool displaceInterface(double radiusMeters, double areaSquareMeters, double volumeChangeCubicMeters,
                       double* displacementMeters) {
    if (!(areaSquareMeters > 0.)) {
        return false;
    }
    const double tripleThicknessMeters = 3. * (volumeChangeCubicMeters / areaSquareMeters);
    const double volumeRatio = 1. + tripleThicknessMeters / radiusMeters;
    if (!(volumeRatio > 0.) || !std::isfinite(volumeRatio)) {
        return false;
    }
    if (displacementMeters) {
        const double radiusRatio = std::cbrt(volumeRatio);
        // Keep the operation order of surfaceHeightMeters for the fixed-base limit.
        *displacementMeters = tripleThicknessMeters / (1. + radiusRatio * (1. + radiusRatio));
    }
    return true;
}

std::optional<double> pressurePascals(const IsostaticProfile& profile, double basalDisplacementMeters,
                                      double heightMeters) {
    if (!(basalDisplacementMeters > -profile.basalRadiusMeters) ||
        !(basalDisplacementMeters - heightMeters < profile.surfaceRadiusMeters - profile.basalRadiusMeters)) {
        return {};
    }

    // Hemingway & Matsuyama (2017), section 2.3, equation (3). The unchanged column
    // above the common datum and below both basal positions cancels. Approximate
    // gravity over each small displacement by its value at that interface.
    const double densityContrast =
        profile.basalDensityKilogramsPerCubicMeter - profile.surfaceDensityKilogramsPerCubicMeter;
    const double pressure =
        profile.surfaceDensityKilogramsPerCubicMeter * profile.surfaceGravityMetersPerSecondSquared * heightMeters +
        densityContrast * profile.basalGravityMetersPerSecondSquared * basalDisplacementMeters;
    if (!std::isfinite(pressure)) {
        return {};
    }
    return pressure;
}

// Specialize the two callers so a batch can share the validated profile and radius ratio.
template <bool includeUncompensatedHeight>
bool solveColumn(const IsostaticProfile& profile, double cellAreaSquareMeters, double basalMassChangeKilograms,
                 double surfaceMassChangeKilograms, IsostaticColumn& column) {
    if (!std::isfinite(cellAreaSquareMeters) || !std::isfinite(basalMassChangeKilograms) ||
        !std::isfinite(surfaceMassChangeKilograms)) {
        return false;
    }

    // Each interface encloses the volume changes of all layers beneath it exactly once.
    const double radiusRatio = profile.basalRadiusMeters / profile.surfaceRadiusMeters;
    const double basalAreaSquareMeters = cellAreaSquareMeters * radiusRatio * radiusRatio;
    const double basalVolumeCubicMeters = basalMassChangeKilograms / profile.basalDensityKilogramsPerCubicMeter;
    const double surfaceVolumeCubicMeters = surfaceMassChangeKilograms / profile.surfaceDensityKilogramsPerCubicMeter;
    double totalVolumeCubicMeters = basalVolumeCubicMeters + surfaceVolumeCubicMeters;
    if ((basalVolumeCubicMeters < 0. && surfaceVolumeCubicMeters > 0.) ||
        (basalVolumeCubicMeters > 0. && surfaceVolumeCubicMeters < 0.)) {
        // Opposing volumes may cancel to less than the rounding error of either division.
        // Recover each signed remainder in kilograms with one final rounding.
        const double basalRemainder =
            std::fma(-basalVolumeCubicMeters, profile.basalDensityKilogramsPerCubicMeter, basalMassChangeKilograms);
        const double surfaceRemainder = std::fma(
            -surfaceVolumeCubicMeters, profile.surfaceDensityKilogramsPerCubicMeter, surfaceMassChangeKilograms);
        totalVolumeCubicMeters += basalRemainder / profile.basalDensityKilogramsPerCubicMeter +
                                  surfaceRemainder / profile.surfaceDensityKilogramsPerCubicMeter;
    }
    if (!displaceInterface(profile.basalRadiusMeters, basalAreaSquareMeters, basalVolumeCubicMeters,
                           &column.basalDisplacementMeters) ||
        !displaceInterface(profile.surfaceRadiusMeters, cellAreaSquareMeters, totalVolumeCubicMeters,
                           &column.heightMeters) ||
        !displaceInterface(profile.surfaceRadiusMeters, cellAreaSquareMeters, surfaceVolumeCubicMeters,
                           includeUncompensatedHeight ? &column.uncompensatedHeightMeters : nullptr)) {
        return false;
    }
    const auto pressure = pressurePascals(profile, column.basalDisplacementMeters, column.heightMeters);
    if (!pressure) {
        return false;
    }
    column.pressureAnomalyPascals = *pressure;
    return true;
}

} // namespace

std::optional<double> compensationPressurePascals(const IsostaticProfile& profile, double basalDisplacementMeters,
                                                  double heightMeters) {
    if (!validProfile(profile)) {
        return {};
    }
    return pressurePascals(profile, basalDisplacementMeters, heightMeters);
}

std::optional<IsostaticColumn> isostaticColumn(const IsostaticProfile& profile, double cellAreaSquareMeters,
                                               double basalMassChangeKilograms, double surfaceMassChangeKilograms) {
    IsostaticColumn column;
    if (!validProfile(profile) || !solveColumn<true>(profile, cellAreaSquareMeters, basalMassChangeKilograms,
                                                     surfaceMassChangeKilograms, column)) {
        return {};
    }
    return column;
}

bool restoreSurfaceColumns(const PlanetMaterials& materials, SilicateColumnState& columns) {
    if (!materials.network || !materials.inventory || !materials.inventory->grid) {
        return false;
    }
    const auto& grid = *materials.inventory->grid;
    const auto& network = *materials.network;
    const auto width = grid.totalCellCount;
    if (grid.sphericalRadiiMeters.size() < 4 || columns.massCounts.size() < 2 * width ||
        columns.massKilograms.size() != columns.massCounts.size() ||
        network.referenceSurfaceMassCounts.size() != width || network.referenceBasalMassCounts.size() != width) {
        return false;
    }
    const auto top = columns.massCounts.size() - width;
    const auto basal = top - width;
    columns.heightMeters.resize(width);
    columns.basalDisplacementsMeters.resize(width);
    const auto reference = referenceIsostasy(grid, network);
    if (width != 0 && !validProfile(reference)) {
        return false;
    }
    for (std::size_t cell = 0; cell < width; ++cell) {
        const auto upper = columns.massCounts[top + cell];
        const auto lower = columns.massCounts[basal + cell];
        if (upper <= 0 || lower <= 0) {
            return false;
        }
        IsostaticColumn shape;
        if (!solveColumn<false>(reference, grid.cellAreasSquareMeters[cell],
                                world::massKilograms({.mass = lower - network.referenceBasalMassCounts[cell]}),
                                world::massKilograms({.mass = upper - network.referenceSurfaceMassCounts[cell]}),
                                shape) ||
            !resolvedRelief(reference, shape)) {
            return false;
        }
        columns.massKilograms[top + cell] = world::massKilograms({.mass = upper});
        columns.massKilograms[basal + cell] = world::massKilograms({.mass = lower});
        columns.heightMeters[cell] = shape.heightMeters;
        columns.basalDisplacementsMeters[cell] = shape.basalDisplacementMeters;
    }
    return true;
}

} // namespace derivean::simulation::planet
