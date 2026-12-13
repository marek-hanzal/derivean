#pragma once

#include "mantle-flow/schema/MantleEdge.hpp"
#include "plate-contact/schema/PlateContactGeometry.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-flux/schema/StockEdge.hpp"

#include <array>
#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct BuoyancySpectrum;
struct MantleCirculationGeometry;
struct SurfaceStrainGeometry;

// Fixed reference geometry. Every lateral pair appears once per layer,
// followed by radial faces in order from the core towards the surface.
struct MantleNetwork {
    std::vector<MantleEdge> edges;
    std::vector<std::array<std::uint32_t, 4>> edgeBySide;
    std::vector<world::StockEdge> faces;
    std::vector<world::QuantityCount> referenceBasalMassCounts;
    std::vector<world::QuantityCount> referenceSurfaceMassCounts;
    std::shared_ptr<const MantleCirculationGeometry> circulation;
    std::shared_ptr<const BuoyancySpectrum> spectrum;
    double basalDensityKilogramsPerCubicMeter{};
    double basalGravityMetersPerSecondSquared{};
    // Closed loops use the upper density as their common volume reference.
    double densityKilogramsPerCubicMeter{};
    double gravityMetersPerSecondSquared{};
    std::shared_ptr<const SurfaceStrainGeometry> strain;
    // One shared arc per lateral edge, in the same orientation as faces in every layer.
    std::vector<PlateContactGeometry> plateContactGeometry;
};

} // namespace derivean::simulation::planet
