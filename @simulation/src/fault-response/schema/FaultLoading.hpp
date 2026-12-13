#pragma once

#include "silicate-strength/schema/SilicateStrength.hpp"

namespace derivean::simulation::planet {

// Accepted increments of side two relative to side one in the material frame.
// Positive normal motion separates the walls. Confinement is compressive.
struct FaultLoading {
    double normalDisplacementMeters{};
    double strikeDisplacementMeters{};
    double verticalDisplacementMeters{};
    double sampleLengthMeters{};
    double durationSeconds{};
    SilicateStrength strength{};
    double confinementPascals{};
};

} // namespace derivean::simulation::planet
