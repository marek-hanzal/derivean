#pragma once

#include "fault-history/schema/FaultWorkspace.hpp"
#include "fault-response/schema/FaultLoading.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"
#include "world-fracture/fn/FaultSection.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <numbers>

namespace derivean::simulation::planet {

// At first connection take parallel strips along the isotherm. The strike
// points towards the warmer side. In an isothermal patch use maximum stretch.
inline FaultMarker initialContact(const SurfaceStrainStencil& stencil, const SurfaceStrain& motion,
                                  std::span<const double> temperatureKelvin, std::uint32_t cell,
                                  double areaSquareMeters) {
    using namespace world;
    Vector3Double gradient{};
    for (unsigned side = 0; side < stencil.neighbors.size(); ++side) {
        const double difference = temperatureKelvin[stencil.neighbors[side]] - temperatureKelvin[cell];
        gradient = addVectors(gradient, scaleVector(stencil.gradientPerMeter[side], difference));
    }
    auto normal = normalizeVector(computeCrossProduct(gradient, motion.up));
    if (computeVectorLengthSquared(normal) == 0.) {
        const double angle = 0.5 * std::atan2(2. * motion.eastNorthStrain, motion.eastStrain - motion.northStrain);
        normal = addVectors(scaleVector(motion.east, std::cos(angle)), scaleVector(motion.north, std::sin(angle)));
    }
    return {.direction = motion.up, .normal = normal, .lengthMeters = std::sqrt(areaSquareMeters)};
}

// Common axial strain of two bonded strips of equal section with free
// transverse contraction. Their axial forces balance. The contribution
// vanishes for equal cooling and for a disconnected other strip.
inline double differentialContraction(double changeKelvin, double otherChangeKelvin, double modulusPascals,
                                      double otherModulusPascals) {
    // One third of the volumetric Boussinesq coefficient. Compare with
    // Lamur et al. (2018), Fig. 4, in docs/credits.md.
    constexpr double linearExpansivityPerKelvin = 1.e-5;
    const auto total = modulusPascals + otherModulusPascals;
    return total > 0. ? linearExpansivityPerKelvin * (otherChangeKelvin - changeKelvin) * (otherModulusPascals / total)
                      : 0.;
}

inline std::optional<FaultLoading> surfaceContactLoading(const world::WorldGrid& grid, const FaultWorkspace& workspace,
                                                         const FaultMarker& marker, std::uint32_t cell,
                                                         double seconds) {
    using namespace world;
    const auto& motion = workspace.motion[cell];
    const auto& strength = workspace.strength[cell];
    // Sample the opposite phase of the same four-cell mode as S07.
    const auto strike = computeCrossProduct(marker.direction, marker.normal);
    const double arc = std::numbers::pi / grid.panelWidth;
    const auto other = locateSurfaceCell(
        grid, addVectors(scaleVector(marker.direction, std::cos(arc)), scaleVector(strike, std::sin(arc))));
    if (other >= grid.totalCellCount) {
        return {};
    }
    const auto contraction =
        differentialContraction(workspace.temperatureChangeKelvin[cell], workspace.temperatureChangeKelvin[other],
                                strength.shearModulusPascals, workspace.strength[other].shearModulusPascals);
    // Evaluate the patch's symmetric strain in its own tangent plane.
    const auto normal = normalizeVector(projectOntoTangentPlane(marker.normal, motion.up));
    const auto tangent = computeCrossProduct(motion.up, normal);
    const auto length = marker.lengthMeters;
    const auto relative = surfaceRelativeDisplacementMeters(motion, normal, length);
    const auto displacement = addVectors(relative, scaleVector(normal, contraction * length));
    const double area = length * length;
    const MaterialContact contact{0, 1, area, scaleVector(normal, area)};
    const std::array<Vector3Double, 2> walls{scaleVector(displacement, -0.5), scaleVector(displacement, 0.5)};
    const auto jump = resolveContactMotion(contact, walls);
    if (!jump) {
        return {};
    }
    return FaultLoading{jump->normalDisplacementMeters,
                        computeDotProduct(jump->tangentialDisplacementMeters, tangent),
                        computeDotProduct(jump->tangentialDisplacementMeters, motion.up),
                        length,
                        seconds,
                        strength,
                        0.,
                        2.};
}

} // namespace derivean::simulation::planet
