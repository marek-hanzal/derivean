#pragma once

#include "geometry/type/Vec3.hpp"
#include "material/type/MaterialDefinition.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/type/Basement.hpp"
#include "tectonics/type/GeologicalMemory.hpp"
#include "volcanism/type/VolcanicFlow.hpp"

#include <array>
#include <cstdint>

namespace derivean::terrain {

// Thread-safe terrain column summary evaluated purely from the immutable planet.
struct TerrainColumn {
    double ground{};
    double rock{};
    double cover{};
    double seaLevel{};
    double geotherm{};
    double digFloor{};
    material::Material surface{material::Material::Bedrock};
    petrology::Basement basement{petrology::Basement::Oceanic};
    double felsicM{};  // solid felsic rock over mafic basement
    double basaltM{};
    double felsicIntrusionM{}; // molten intrusive felsic rock beneath the solid crust
    double maficIntrusionM{};
    double residueM{}; // compacted eclogite at the base of the crust
    double geologicalLavaM{}; // retained extrusive melt at the top of the column
    double slope{};    // dimensionless tangent slope |grad h| in m/m (= tan(angle))
    double valley{};   // 0..1 fluvial valley floor index
    double ridge{};    // 0..1 sharp crest / alpine arete index
    bool oceanConnected{true}; // false inside landlocked continental interiors (dry sub-0 basins & canyons)
    double temperatureK{288.15}; // local annual mean temperature (K) at ground elevation (DREV-032)
    double precipitation{0.8};   // local annual precipitation (m/yr) driving soil weathering & karst dissolution
    double freshwaterLevel{ocean::DryWaterLevel}; // inland standing water surface elevation (m)
    double riverLevel{ocean::DryWaterLevel};      // running channel surface elevation (m)
    geometry::Vec3 riverVelocity{};               // m/s tangent channel velocity in ECEF
    double riverDischarge{};      // persisted fluvial drainage discharge Q (m^3/yr; DREV-014)
    bool marinePool{};            // inland water retained from a marine spill
    volcanism::VolcanicDepositSample volcanicDeposit;
    material::Material preVolcanicSurface{material::Material::Air};
    double preVolcanicCoverM{};
    double iceThicknessM{};       // m of spatial glacier ice (IceState::thicknessM) remaining after volcanic melt
    double seaIceFraction{};      // 0..1 authoritative marine sea-ice concentration (ocean.seaIce; Millero 1978)
    double seaIceThicknessM{};    // m floating marine sea-ice slab thickness (> 0 for consolidated pack)
    double seaIceTopM{ocean::DryWaterLevel};    // m Archimedes freeboard elevation above marine surface
    double seaIceBottomM{ocean::DryWaterLevel}; // m Archimedes submerged draft elevation below marine surface
    double sedimentCoverM{};      // m of compacted sub-glacial/pre-volcanic sediment cover
    double basaltSedimentM{};     // m mafic/basaltic fraction of surficial sediment cover
    material::Material sedimentSurface{material::Material::Bedrock};
    material::Material cascadeLithology{material::Material::Air}; // active cascade bedrock lithology when valid
    double primordialSilicaMassFraction{};
    double primordialMeltFraction{};
    double primordialExposure{1.0}; // continuous [0..1] melt exposure (0.5 = crust/magma shoreline)
    double primordialCrustM{};
    double impactHeatK{};        // K residual surface heating from cooling impact melt sheet (Carslaw & Jaeger 1959)
    std::array<tectonics::StratigraphicUnit, tectonics::MaxStratigraphicUnits> strata{};
    uint8_t strataCount{};       // ordered bottom [0] -> top [strataCount - 1] persistent stratigraphic units
    float surfaceCompetence{0.75f};
};

} // namespace derivean::terrain
