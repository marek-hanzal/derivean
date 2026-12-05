#pragma once

#include "carbon/type/CarbonState.hpp"
#include "glaciology/type/IceState.hpp"
#include "grid/type/IcoGrid.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "impacts/type/ImpactState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "mantle/type/MantleSample.hpp"
#include "mantle/type/MantleState.hpp"
#include "ocean/type/OceanState.hpp"
#include "planet/type/EventLedger.hpp"
#include "planet/type/GeologyStatus.hpp"
#include "planet/type/PlanetLedger.hpp"
#include "planet/type/PlanetaryState.hpp"
#include "radiation/type/HeatContext.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"
#include "volcanism/type/VolcanicState.hpp"
#include "weather/type/ClimateState.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::landform {
struct Landform;
} // namespace derivean::landform

namespace derivean::channels {
struct RiverWater;
} // namespace derivean::channels

namespace derivean::tectonics {
struct CrustTransportGeometry;
} // namespace derivean::tectonics

namespace derivean::volcanism {
struct VolcanicDepositSnapshot;
} // namespace derivean::volcanism

namespace derivean::planet {

// Single authoritative tectonic & geological simulation level: L5 = 10,242 Voronoi cells
// (~223 km mean spacing, matching the physical validity regime h >= H_lith of 2D thin-sheet
// lithospheric mechanics; England & McKenzie 1982; Bird 1998, docs/credits/planet.md).
// Finer surface relief, river channels, globe display meshes, and local voxel horizons project
// directly from this single authoritative planetary truth.
inline constexpr int DefaultGridLevel = 5;

// Material and mechanical state on the spherical finite-volume mesh. Each snapshot owns its fields.
struct Planet {
    uint64_t seed{};
    double time{};                            // yr since planet formation (0 = molten Hadean)
    double pendingYears{};                    // yr accumulated during real-time play toward next geological update
    double nextStepYears{};                   // cached interval for this committed state, zero before evaluation
    double primitiveSilicaMassFraction{0.45}; // bulk silicate mantle seeded at planet formation

    // Shared immutable multi-resolution geometry and mantle-to-cell coupling caches.
    grid::PlanetaryGrids grids;
    std::shared_ptr<const grid::IcoGrid> grid; // transitional alias of grids.tectonic during Phase 1
    std::shared_ptr<const tectonics::CrustTransportGeometry> crustTransport;
    std::shared_ptr<const std::vector<grid::TriangleSample>> mantleSurfaceSamples;
    std::shared_ptr<const std::vector<mantle::MantleInterpolation>> mantleCellSamples;
    std::vector<float> mantleTemp; // K cached mantle thermal anomaly per Voronoi cell

    // Domain-owned planetary state structs.
    mantle::MantleState mantle;
    tectonics::CrustState crust;
    rheology::LidState lid;
    tectonics::TectonicsState tectonics;
    isostasy::TopographyState topography;
    ocean::OceanState ocean;
    hydrology::HydrologyState hydrology;
    glaciology::IceState ice;
    weather::ClimateState climate;
    carbon::CarbonState carbon;
    impacts::ImpactState impacts;
    volcanism::VolcanicState volcanism;
    EventLedger events;
    PlanetLedger ledger;
    PlanetaryState state;
    radiation::RadiativeBenchmarkOverride radiativeBenchmark{};

    // Remaining W4 opaque refinement snapshots.
    std::shared_ptr<const volcanism::VolcanicDepositSnapshot> volcanicDeposits;
    std::shared_ptr<const landform::Landform> landform;
    std::shared_ptr<const channels::RiverWater> riverWater;

    // Transactional geological step policy, last outcome, and optional test fault injection hook.
    GeologyStepPolicy geologyPolicy{};
    GeologyStepStatus lastGeologyStatus{};
    std::shared_ptr<GeologyFaultInjection> faultInjection;

    bool operator==(const Planet&) const = default;
};

} // namespace derivean::planet
