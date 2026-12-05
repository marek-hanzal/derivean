#pragma once

#include "tectonics/type/SlabPath.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::rheology {
struct LidMomentumGeometry;
} // namespace derivean::rheology

namespace derivean::tectonics {

struct ArcGeometry;

struct SlabWater {
    double shallow{}; // m³ mineral-bound water from the upper hydrated crust
    double buried{};  // m³ mineral-bound water from the buried hydrated crust
    bool operator==(const SlabWater&) const = default;
};

struct ArcSupply {
    double basalt{};             // m³ basalt equivalent recycled during the preceding interval
    double water{};              // m³ liquid equivalent released during the same interval
    double sweptAreaM2{};        // m² attached slab travel beyond the arc times contact length (McKenzie 1969)
    double activeLengthMYears{}; // m·yr contact length times interval actively advancing beyond the arc
    double dipLengthMYears{};    // rad·m·yr dip-weighted active length-time for dynamic corner flow (England & Wilkins 2004)
    bool operator==(const ArcSupply&) const = default;
};

struct TectonicsState {
    bool nucleated{};                       // a conductive solid lid can carry stress
    std::vector<float> damage;              // 0..1 permanent weakening with slow healing
    std::vector<float> faultPlasticSlipM;   // m advected localized plastic slip with thermal healing (Li & Gurnis 2024)
    // m³ basalt, including basaltic sediment, in slabs attached to each
    // outgoing face. Slot k dips below the cell's kth neighbor.
    std::vector<std::array<double, 6>> slabBasalt;
    // kg of signed mass anomaly in mechanically attached deep slabs on those faces.
    // Rock mass remains accounted by the slab and mantle material ledgers.
    std::vector<std::array<double, 6>> slabPullMass;
    // J of cold-slab thermal enthalpy deficit carried by mechanically attached deep slabs
    // (McKenzie 1969; Stein & Stein 1996; Syracuse et al. 2010), owned by the slab itself
    // so upper-mantle cooling stays independent of later surface donor-cell changes.
    std::vector<std::array<double, 6>> slabThermalDeficitJ;
    std::vector<std::array<SlabWater, 6>> slabWater; // same contacts, allocated on hydration
    std::vector<SlabPathContact> underthrust;        // sparse directed shallow paths in donor order
    std::vector<ArcSupply> arcSupply;                // previous interval's throughput at the wedge columns
    StructuralFabric fabric;                         // L5 structural fabric, edge kinematics, and facies contract
    std::shared_ptr<const ArcGeometry> arcGeometry;
    std::shared_ptr<const rheology::LidMomentumGeometry> lidGeometry;
    double lastForceError{};      // latest viscoplastic nonlinear force residual (<= 1.0 converged)
    bool lastSolveConverged{true}; // true when nonlinear solver met force error <= 1.0
    bool operator==(const TectonicsState&) const = default;
};

} // namespace derivean::tectonics
