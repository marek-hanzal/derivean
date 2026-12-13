#include "relief-load/fn/OpeningLoads.hpp"

#include "buoyancy-load/fn/LoadProjection.hpp"
#include "buoyancy-load/fn/SphericalTraction.hpp"
#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"
#include "free-surface/fn/SurfaceInputs.hpp"
#include "relief-potential/fn/ReliefPotential.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "silicate-strength/fn/CrystalContactFractions.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-time/fn/ExactSum.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planet {
namespace {

// Use the two pending load slots for a signed force and its rounding residual.
// TwoSum (Knuth, credits.md) retains a weak contact between opposing large ones.
bool collectThrustForces(const world::WorldGrid& grid, std::span<const world::Underthrust> contacts,
                         std::span<std::array<double, 2>> forcesNewtons) {
    std::ranges::fill(forcesNewtons, std::array<double, 2>{});
    const auto add = [&](std::uint32_t cell, double newtons) {
        auto& [force, remainder] = forcesNewtons[cell];
        const auto [sum, residual] = world::exactSum(force, newtons);
        force = sum;
        remainder += residual;
    };
    unsigned nextFace{};
    for (const auto& contact : contacts) {
        const auto host = contact.hostCellIndex;
        const auto source = contact.sourceCellIndex;
        const auto side = contact.hostSide;
        const double force = contact.normalForceNewtons;
        if (host >= grid.totalCellCount || source >= grid.totalCellCount || side >= 4 || 4 * host + side < nextFace ||
            source != world::surfaceNeighbors(grid, host)[side] || contact.massCounts <= 0 ||
            !positiveFinite(contact.footprintSquareMeters) || force < 0. || !std::isfinite(force)) {
            return false;
        }
        nextFace = 4 * host + side + 1;
        add(source, -force);
        add(host, force);
    }
    return true;
}

} // namespace

bool openingLoads(const world::WorldGrid& grid, const IsostaticProfile& reference, const SilicateColumnState& columns,
                  std::span<const MantleResponse> responses, const BuoyancySpectrum& spectrum,
                  MantleWorkspace& workspace) {
    auto& exchange = workspace.plate.exchange;
    const auto& sections = workspace.plate.sections;
    const auto count = grid.totalCellCount;
    constexpr auto upper = mantleLayers - 1;
    const auto waveNumbers = buoyancyWaveNumbersPerMeter(grid, responses);
    if (!waveNumbers || columns.meltMassFraction.size() != responses.size() || exchange.size() != count ||
        columns.heightMeters.size() != count || columns.basalDisplacementsMeters.size() != count ||
        grid.sphericalRadiiMeters.size() != mantleLayers + 2 || (!sections.empty() && sections.size() != count) ||
        !spectrum.factors) {
        return false;
    }
    const auto connection = [&](std::size_t cell) {
        return sections.empty() ? 1. : sections[cell].strength.shearModulusPascals / intactShearModulusPascals;
    };
    const auto substrate = [&](std::size_t cell) {
        return columns.meltMassFraction[(upper - 1) * count + cell];
    };
    // These are exact omissions of zero terms. Each column keeps its own
    // continuous contact fractions in mixed states and at the moving front.
    bool welded{}, sliding{};
    for (std::size_t cell = 0; cell < count; ++cell) {
        const double connected = connection(cell);
        const double melt = substrate(cell);
        if (!(melt >= 0. && melt <= 1.) || !(connected >= 0. && connected <= 1.)) {
            return false;
        }
        const auto contact = crystalContactFractions(melt);
        welded |= connected * contact.connected > 0.;
        sliding |= connected * contact.open > 0.;
    }
    if (welded && !projectDeepShear(grid, spectrum, responses, workspace.shear)) {
        return false;
    }
    workspace.reliefLoads.resize(count);
    const bool hasThrust = !workspace.underthrusts.empty();
    if (hasThrust && !collectThrustForces(grid, workspace.underthrusts, workspace.reliefLoads)) {
        return false;
    }
    const auto& radii = grid.sphericalRadiiMeters;
    const auto gravity = reference.surfaceGravityMetersPerSecondSquared;
    const double surfaceWeight = reference.surfaceDensityKilogramsPerCubicMeter * gravity;
    const double basalWeight =
        (reference.basalDensityKilogramsPerCubicMeter - reference.surfaceDensityKilogramsPerCubicMeter) *
        reference.basalGravityMetersPerSecondSquared;
    static_assert(mantleLayers == surfaceLoadLayers);
    const double thickness = reference.surfaceRadiusMeters - reference.basalRadiusMeters;
    std::array<LoadProjection, mantleLayers> projections{};
    std::array<double, mantleLayers> fluid{}, slidingWork{};
    for (unsigned layer = 0; layer < mantleLayers; ++layer) {
        const double density = layer == upper ? reference.surfaceDensityKilogramsPerCubicMeter
                                              : reference.basalDensityKilogramsPerCubicMeter;
        fluid[layer] = density * buoyancyDepthMeters(reference.surfaceRadiusMeters - radii[layer + 1],
                                                     radii[layer + 1] - radii[layer], (*waveNumbers)[layer]);
        projections[layer] =
            loadProjection(thickness, (*waveNumbers)[layer], reference.surfaceRadiusMeters - radii[layer + 1],
                           radii[layer + 1] - radii[layer], density);
        if (sliding && layer < upper) {
            const auto depth =
                sphericalTractionDepthMeters(radii[layer], radii[layer + 1], radii.front(), reference.basalRadiusMeters,
                                             (*waveNumbers)[layer] * grid.planetRadiusMeters);
            if (!depth) {
                return false;
            }
            slidingWork[layer] = density * *depth;
        }
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        const double openingHeight = columns.heightMeters[cell];
        const double openingBase = columns.basalDisplacementsMeters[cell];
        if (!validSurfaceColumn(grid, cell, openingHeight) || !(openingBase > -reference.basalRadiusMeters) ||
            !(openingBase - openingHeight < thickness)) {
            return false;
        }
        const double upperViscosity = responses[upper * count + cell].dynamicViscosityPascalSeconds;
        if (!positiveFinite(upperViscosity)) {
            return false;
        }
        const double ratio = responses[(upper - 1) * count + cell].dynamicViscosityPascalSeconds / upperViscosity;
        double surfaceForce{}, basalForce{}, fluidSupport{}, slidingBase{};
        for (unsigned layer = 0; layer < mantleLayers; ++layer) {
            const auto& response = responses[layer * count + cell];
            if (!positiveFinite(response.dynamicViscosityPascalSeconds) ||
                !positiveFinite(response.densityKilogramsPerCubicMeter) ||
                !std::isfinite(response.expansivityPerKelvin)) {
                return false;
            }
            const auto& projection = projections[layer];
            const double acceleration = response.buoyancyMetersPerSecondSquared;
            fluidSupport += fluid[layer] * acceleration;
            slidingBase += slidingWork[layer] * acceleration;
            if (!welded) {
                continue;
            }
            const double denominator = projection.freeDenominator + ratio * projection.mixedDenominator;
            const double scaled = acceleration / denominator;
            const double surface = scaled * (projection.surface + ratio * projection.mixedSurface);
            const double base =
                scaled * (projection.base + ratio * projection.mixedBase) + acceleration * projection.normal;
            if (layer < spectrum.constantMeters.size()) {
                // Short waves die out with source depth. Resolve that shear spectrum in
                // the weak substrate limit, retaining the local viscosity correction
                // at the layer scale. The reaction on the other cut preserves total work.
                const double deep = reference.basalDensityKilogramsPerCubicMeter *
                                    workspace.shear.projected[cell][layer] * (projection.freeDenominator / denominator);
                surfaceForce += deep;
                basalForce += (surface + base) - deep;
            } else {
                surfaceForce += surface;
                basalForce += base;
            }
        }
        // The slip part has two shear-free faces. The lid's two work integrals
        // are equal there. Deep buoyancy acts only on its moving base.
        const auto contact = crystalContactFractions(substrate(cell));
        const auto& lid = projections[upper];
        const double slidingLid =
            responses[upper * count + cell].buoyancyMetersPerSecondSquared * lid.surface / lid.freeDenominator;
        surfaceForce = std::lerp(surfaceForce, slidingLid, contact.open);
        basalForce = std::lerp(basalForce, slidingBase + slidingLid, contact.open);
        // Where the upper layer itself is melt there is only one exposed surface.
        const double connected = connection(cell);
        surfaceForce = std::lerp(fluidSupport, surfaceForce, connected);
        basalForce *= connected;
        if (hasThrust) {
            // Contact area is already integrated. Apply the reaction only at
            // the surface, in Pa over each column's own reference area.
            const auto [force, remainder] = workspace.reliefLoads[cell];
            surfaceForce += (force + remainder) / grid.cellAreasSquareMeters[cell];
        }
        const double upperSupport = surfaceForce / surfaceWeight;
        const double totalSupport = (surfaceForce + basalForce) / surfaceWeight;
        const double basalLoad = basalWeight * openingBase - basalForce;
        if (!std::isfinite(totalSupport) || !std::isfinite(basalLoad) || !std::isfinite(upperSupport)) {
            return false;
        }
        exchange[cell] = {.excessHeadMeters = openingHeight - upperSupport,
                          .dynamicSupportMeters = totalSupport,
                          .upperSupportMeters = upperSupport,
                          .basalLoadPascals = basalLoad,
                          .slidingFraction = connected * contact.open};
        workspace.reliefLoads[cell] = {exchange[cell].excessHeadMeters, basalLoad};
    }
    if (!sliding) {
        return true;
    }
    workspace.relief.factors = spectrum.factors;
    return reliefPotential(grid, spectrum.factors->transform, workspace.reliefLoads, workspace.relief);
}

} // namespace derivean::simulation::planet
