#pragma once

namespace derivean::tectonics {

struct CrustAlteration {
    double shallowWater{};      // m³ liquid equivalent bound in upper altered basalt
    double buriedWater{};       // m³ liquid equivalent bound in deep altered basalt / serpentinite
    double residue{};           // m³ basalt equivalent of dense eclogite residue (> mantle density)
    double sedimentPoreWater{}; // m³ liquid equivalent held in compacted sediment pores
    double granulite{};         // m³ basalt equivalent of dense lower-crustal garnet granulite (~3200 kg/m³, Ito & Kennedy 1971)
    bool operator==(const CrustAlteration&) const = default;
};

} // namespace derivean::tectonics
