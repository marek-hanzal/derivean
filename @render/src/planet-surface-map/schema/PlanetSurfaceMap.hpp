#pragma once

#include "fault-survey/schema/FaultSurvey.hpp"
#include "hydrostatic-section/schema/HydrostaticSection.hpp"
#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "planet-surface-map/schema/MaterialSwatch.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/schema/SilicateMeltingInterval.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const ::derivean::world::WorldGrid> grid;
    std::uint64_t worldRunIdentifier = 0U;
    std::uint64_t snapshotRevision = 0U;
    std::uint64_t visualRevision = 0U;
    PlanetSurfaceMapLayer surfaceHeight{}; // Signed metres from the reference sphere, independent of slice depth.
    PlanetSurfaceMapLayer cellArea;        // Square kilometers, indexed by surface cell.
    PlanetSurfaceMapLayer cellVolume;      // Cubic meters sampled once per surface direction.
    PlanetSurfaceMapLayer material{};      // Indices into the current slice's categorical legend.
    std::vector<MaterialSwatch> materialLegend{};
    PlanetSurfaceMapLayer density{}; // kg/m³. Undefined point quantities use NaN and their category color.
    PlanetSurfaceMapLayer specificInternalEnergy{}; // J/kg
    PlanetSurfaceMapLayer energyDeviation{};        // J/kg relative to the initial material reference.
    PlanetSurfaceMapLayer temperature{};            // K
    PlanetSurfaceMapLayer meltFraction{};           // Melt mass / silicate mass.
    // Computed only on demand. A depth change invalidates the local value, never the column integral.
    PlanetSurfaceMapLayer shearStrength{};  // Pa retained after the comparison load, NaN outside silicate.
    PlanetSurfaceMapLayer shellThickness{}; // Equivalent supporting thickness in metres from the displaced surface.
    bool supportReadFailed = false;
    std::shared_ptr<const simulation::planet::FaultSurvey> faultSurvey{};
    std::shared_ptr<const simulation::planet::MantleFlow> mantleFlow{};
    std::vector<std::uint32_t> mantleLayerIndices{}; // Only finite velocity samples have a mantle owner.
    PlanetSurfaceMapLayer radialVelocity{};          // m/s at interval start, positive outwards.
    PlanetSurfaceMapLayer mixingHeat{};              // Net joules received over the interval.
    std::optional<SilicateMeltingInterval> meltingInterval{};
    std::shared_ptr<const ::derivean::world::MaterialInventory> inventory;
    std::shared_ptr<const simulation::planet::HydrostaticProfile> hydrostaticProfile{};
    std::optional<engine::HydrostaticSection> hydrostatics{};
    // Each radial layer stores one value and one display color for the entire sphere.
    PlanetSurfaceMapLayer gravity{};  // m/s²
    PlanetSurfaceMapLayer pressure{}; // Pa
    double volumeDepthMeters = 0.0;   // Depth below the reference sphere, negative above it.
    bool depthReadFailed = false;
    PlanetSurfaceMapLayer solarIrradiance; // Incident watts per square meter at the same snapshot.
    PlanetSurfaceMapLayer solarEnergy;     // Incident joules per square meter over the last step, empty if unavailable.
};

} // namespace derivean::render::world
