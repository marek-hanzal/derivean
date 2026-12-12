#pragma once

namespace derivean::simulation::halogen {

// Coexisting silicate melt and bridgmanite. Atom counts describe the crystal per three oxygen atoms.
struct BridgmaniteMelt {
    double pressurePascals;
    double temperatureKelvin;
    double aluminiumPerFormula;
    double siliconPerFormula;
};

} // namespace derivean::simulation::halogen
