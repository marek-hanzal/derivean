#pragma once

namespace derivean::tectonics {

struct CrustAlteration {
    double shallowWater{}; // m³ liquid equivalent in basalt within reach of circulation
    double buriedWater{};  // m³ liquid equivalent below the zone of circulation
    double residue{};      // m³ basalt equivalent after felsic melt extraction
};

} // namespace derivean::tectonics
