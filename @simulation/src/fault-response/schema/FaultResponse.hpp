#pragma once

namespace derivean::simulation::planet {

// Carried in the material frame. Engineering shear strains and signed offsets
// use the same two tangents. Closure restores contact but cannot rebond it.
struct FaultResponse {
    double elasticNormalStrain{};
    double elasticStrikeStrain{};
    double elasticVerticalStrain{};
    double openingMeters{};
    double strikeSlipMeters{};
    double verticalSlipMeters{};
    bool fractured{};

    bool operator==(const FaultResponse&) const = default;
};

} // namespace derivean::simulation::planet
