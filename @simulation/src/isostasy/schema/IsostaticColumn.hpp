#pragma once

namespace derivean::simulation::planet {

struct IsostaticColumn {
    double basalDisplacementMeters{};
    double heightMeters{};
    // Diagnostic surface with the same upper stock but the original basal stock.
    double uncompensatedHeightMeters{};
    double pressureAnomalyPascals{};
};

} // namespace derivean::simulation::planet
