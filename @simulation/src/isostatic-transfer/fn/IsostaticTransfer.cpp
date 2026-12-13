#include "isostatic-transfer/fn/IsostaticTransfer.hpp"

#include "buoyancy-load/fn/LoadProjection.hpp"
#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"
#include "free-surface/fn/SurfaceInputs.hpp"
#include "layered-relaxation/fn/LayeredResponse.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

bool openingLoads(const world::WorldGrid& grid, const IsostaticProfile& reference, const SilicateColumnState& columns,
                  std::span<const MantleResponse> responses, std::span<SurfaceExchange> exchange,
                  std::span<const PlateSection> sections, const BuoyancySpectrum& spectrum, ShearWorkspace& shear) {
    const auto waveNumbers = buoyancyWaveNumbersPerMeter(grid, responses);
    if (!waveNumbers) {
        return false;
    }
    // A fully open melt uses only the half-space response. No shear work is needed there.
    const bool joined = sections.empty() || std::ranges::any_of(sections, [](const PlateSection& section) {
                            return section.strength.shearModulusPascals != 0.;
                        });
    if (joined && !projectDeepShear(grid, spectrum, responses, shear)) {
        return false;
    }
    const auto& radii = grid.sphericalRadiiMeters;
    const auto count = grid.totalCellCount;
    const auto gravity = reference.surfaceGravityMetersPerSecondSquared;
    const double surfaceWeight = reference.surfaceDensityKilogramsPerCubicMeter * gravity;
    const double basalWeight =
        (reference.basalDensityKilogramsPerCubicMeter - reference.surfaceDensityKilogramsPerCubicMeter) *
        reference.basalGravityMetersPerSecondSquared;
    static_assert(mantleLayers == surfaceLoadLayers);
    constexpr auto upper = mantleLayers - 1;
    const double thickness = reference.surfaceRadiusMeters - reference.basalRadiusMeters;
    std::array<LoadProjection, mantleLayers> projections{};
    std::array<double, mantleLayers> fluid{};
    for (unsigned layer = 0; layer < mantleLayers; ++layer) {
        const double density = layer == upper ? reference.surfaceDensityKilogramsPerCubicMeter
                                              : reference.basalDensityKilogramsPerCubicMeter;
        fluid[layer] = density * buoyancyDepthMeters(reference.surfaceRadiusMeters - radii[layer + 1],
                                                     radii[layer + 1] - radii[layer], (*waveNumbers)[layer]);
        projections[layer] =
            loadProjection(thickness, (*waveNumbers)[layer], reference.surfaceRadiusMeters - radii[layer + 1],
                           radii[layer + 1] - radii[layer], density);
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
        double surfaceForce{}, basalForce{}, fluidSupport{};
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
            const double denominator = projection.freeDenominator + ratio * projection.mixedDenominator;
            const double scaled = acceleration / denominator;
            const double surface = scaled * (projection.surface + ratio * projection.mixedSurface);
            const double base =
                scaled * (projection.base + ratio * projection.mixedBase) + acceleration * projection.normal;
            if (joined && layer < spectrum.constantMeters.size()) {
                // Short waves die out with source depth. Resolve that shear spectrum in
                // the weak substrate limit, retaining the local viscosity correction
                // at the layer scale. The reaction on the other cut preserves total work.
                const double deep = reference.basalDensityKilogramsPerCubicMeter * shear.projected[cell][layer] *
                                    (projection.freeDenominator / denominator);
                surfaceForce += deep;
                basalForce += (surface + base) - deep;
            } else {
                surfaceForce += surface;
                basalForce += base;
            }
        }
        // A permeable melt has no independently loaded material cut.
        // Project its single degree of freedom directly from the surface,
        // at the wavelength of the forcing (Eksinchol et al., Appendix A).
        const double connected =
            sections.empty() ? 1. : sections[cell].strength.shearModulusPascals / intactShearModulusPascals;
        surfaceForce = std::lerp(fluidSupport, surfaceForce, connected);
        basalForce *= connected;
        const double upperSupport = surfaceForce / surfaceWeight;
        const double totalSupport = (surfaceForce + basalForce) / surfaceWeight;
        const double basalLoad = basalWeight * openingBase - basalForce;
        if (!std::isfinite(totalSupport) || !std::isfinite(basalLoad)) {
            return false;
        }
        exchange[cell] = {.excessHeadMeters = openingHeight - upperSupport,
                          .dynamicSupportMeters = totalSupport,
                          .upperSupportMeters = upperSupport,
                          .basalLoadPascals = basalLoad};
    }
    return true;
}

// The same face-normal reconstruction as for closed circulation. Taking
// centre differences directly would drive spurious flow along panel seams.
bool normalDifference(const world::WorldGrid& grid, const MantleEdge& edge, std::span<const SurfaceExchange> columns,
                      double& surfaceDropMeters, double& basalDropPascals, double& widthToDistance) {
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = surfaceStartCorner[edge.firstSide];
    const auto chord = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
    const auto normal = world::normalizeVector(world::computeCrossProduct(chord, corners[start]));
    const auto first = faceNormalStencil(grid, edge.first, edge.firstSide);
    const auto second = faceNormalStencil(grid, edge.second, edge.secondSide);
    const auto projection = [&](std::uint32_t cell) {
        return world::computeDotProduct(normal, grid.cellDirections[cell]);
    };
    const auto head = [&](std::uint32_t cell) {
        return columns[cell].excessHeadMeters;
    };
    const double distance = sampleFaceNormal(second, projection) - sampleFaceNormal(first, projection);
    const double width = 2. * std::asin(0.5 * world::computeVectorLength(chord));
    if (!positiveFinite(distance) || !positiveFinite(width)) {
        return false;
    }
    surfaceDropMeters = sampleFaceNormal(first, head) - sampleFaceNormal(second, head);
    const auto load = [&](std::uint32_t cell) {
        return columns[cell].basalLoadPascals;
    };
    basalDropPascals = sampleFaceNormal(first, load) - sampleFaceNormal(second, load);
    widthToDistance = width / distance;
    return true;
}

} // namespace

bool requestReliefTransfer(const world::WorldGrid& grid, const MantleNetwork& network,
                           const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                           double seconds, MantleWorkspace& workspace) {
    const auto count = grid.totalCellCount;
    const auto edges = network.edges.size();
    const double density = network.densityKilogramsPerCubicMeter;
    auto& plate = workspace.plate;
    plate.exchange.resize(count);
    plate.mobility.resize(edges);
    plate.basalMobility.resize(edges);
    workspace.surfaceKilograms.resize(edges);
    workspace.basalKilograms.resize(edges);
    if (columns.basalDisplacementsMeters.size() != count ||
        (!plate.sections.empty() && plate.sections.size() != count) ||
        !validSurfaceInputs(grid, network.edges, columns.heightMeters, density, plate.exchange,
                            workspace.surfaceKilograms) ||
        !(seconds >= 0.) || !std::isfinite(seconds) || !positiveFinite(network.gravityMetersPerSecondSquared) ||
        !positiveFinite(network.basalGravityMetersPerSecondSquared) ||
        !positiveFinite(network.basalDensityKilogramsPerCubicMeter)) {
        return false;
    }
    const auto reference = referenceIsostasy(grid, network);
    if (!network.spectrum || !openingLoads(grid, reference, columns, responses, plate.exchange, plate.sections,
                                           *network.spectrum, workspace.shear)) {
        return false;
    }
    const double substrateDensity = reference.basalDensityKilogramsPerCubicMeter;
    const double gravity = reference.surfaceGravityMetersPerSecondSquared;
    const double surfaceWeight = density * gravity;
    const double basalWeight = (substrateDensity - density) * reference.basalGravityMetersPerSecondSquared;
    const double waveNumber = grid.panelWidth / grid.planetRadiusMeters;
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const auto mode = layeredMode(waveNumber * (reference.surfaceRadiusMeters - reference.basalRadiusMeters));
    const double gravityTime = 1. / std::sqrt(gravity * waveNumber);
    for (std::size_t index = 0; index < edges; ++index) {
        if (!validSurfaceEdge(grid, network.edges, index)) {
            return false;
        }
        const auto& edge = network.edges[index];
        const auto sum = [&](unsigned layer) {
            const auto offset = layer * count;
            return responses[offset + edge.first].dynamicViscosityPascalSeconds +
                   responses[offset + edge.second].dynamicViscosityPascalSeconds;
        };
        const double connected = plate.sections.empty()
                                     ? 1.
                                     : std::min(plate.sections[edge.first].strength.shearModulusPascals,
                                                plate.sections[edge.second].strength.shearModulusPascals) /
                                           intactShearModulusPascals;
        const auto response = layeredResponse(mode, sum(mantleLayers - 1), sum(mantleLayers - 2), waveNumber,
                                              gravityTime, surfaceWeight, basalWeight, seconds, connected);
        double head{}, basalLoad{}, metric{};
        if (!response || !normalDifference(grid, edge, plate.exchange, head, basalLoad, metric)) {
            return false;
        }
        // The upper stock changes with h - b and the lower with b.
        // A membrane potential on the upper stock adds opposite pressures
        // on the two cuts. Apply its derivative to both requests.
        const double surfaceLoad = surfaceWeight * head;
        const double area = spacing * spacing * metric;
        const double upper = response->upperMetersPerPascalSecond;
        const double lower = response->basalMetersPerPascalSecond;
        const double common = response->commonMetersPerPascalSecond;
        const double surface = density * area * (upper * surfaceLoad - lower * basalLoad) * seconds;
        const double basal =
            substrateDensity * area * (common * (surfaceLoad + basalLoad) + lower * basalLoad) * seconds;
        const double mobility = density * density * area * (upper + lower);
        const double crossMobility = -density * substrateDensity * area * lower;
        if (!std::isfinite(surface) || !std::isfinite(basal) || !positiveFinite(mobility) ||
            !std::isfinite(crossMobility)) {
            return false;
        }
        workspace.surfaceKilograms[index] = surface;
        workspace.basalKilograms[index] = basal;
        plate.mobility[index] = mobility;
        plate.basalMobility[index] = crossMobility;
        plate.exchange[surface > 0. ? edge.first : edge.second].pressureOutflowKilograms += std::abs(surface);
        plate.exchange[surface > 0. ? edge.second : edge.first].pressureInflowKilograms += std::abs(surface);
    }
    return true;
}

} // namespace derivean::simulation::planet
