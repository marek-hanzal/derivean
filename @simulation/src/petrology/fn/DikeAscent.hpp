#pragma once

#include <span>

namespace derivean::petrology {

struct DikeRoofLayer {
    double thicknessM{};
    double densityKgM3{};
    double wallKelvin{};
};

struct DikeSupply {
    double areaM2{};
    double volumeM3{};
    double waterM3{};
    double magmaKelvin{};
    double seconds{};
    double sourceDensityKgM3{};
    double liquidDensityKgM3{2700.0}; // anhydrous melt density: ~2700 basalt, ~2420 andesite/dacite (Lange & Carmichael 1987)
};

// Giordano, Russell & Dingwell (2008, EPSL 271, Table 1) VFT silicate melt viscosity (Pa·s)
// for Gale et al. (2013) mean ALL-MORB basalt as a function of temperature (K) and H2O (wt%).
double basaltMeltViscosityPaS(double magmaKelvin, double waterWtPct);

// Fraction of an ascending mafic magma batch that reaches the surface as
// extrusive lava rather than arresting by neutral buoyancy or freezing along
// the dike walls as an intrusion (Davis et al. 2020; Lister 1994a; O'Neill et al. 2007).
double dikeExtrusiveShare(const DikeSupply& supply, std::span<const DikeRoofLayer> topToBase);

} // namespace derivean::petrology
