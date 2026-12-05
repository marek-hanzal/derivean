#pragma once

#include "petrology/type/Basement.hpp"
#include "tectonics/type/CrustAlteration.hpp"
#include "tectonics/type/MagmaticCrust.hpp"

#include <array>
#include <vector>

namespace derivean::tectonics {

// Conservative finite-volume crust reservoirs and crustal thermal/compositional state per Voronoi cell.
struct CrustState {
    std::vector<double> felsic;             // m³ buoyant continental crust (0 everywhere at t = 0)
    std::vector<double> primordialMafic;    // m³ basalt equivalent in the shallow primordial melt
    std::vector<double> basalt;             // m³ dense mafic oceanic crust
    std::vector<double> sediment;           // m³ of felsic source rock now in transported cover
    std::vector<double> basaltSediment;     // m³ of basaltic source rock now in transported cover
    std::vector<MagmaticCrust> magmaticCrust; // mafic intrusions and lava, and felsic melt per cell
    std::vector<CrustAlteration> alteredCrust; // hydrated basalt and dense residue, allocated after wetting
    std::vector<petrology::Basement> basement;
    std::vector<float> crust;               // m total crust thickness (felsic + basalt + sediment) / area
    std::vector<float> crustAge;            // yr since ridge/magma resurfacing
    std::vector<float> meltTime;            // yr of last extrusive/surface magmatic event
    std::vector<float> underplateAnomalyK;  // K transient lower-crustal thermal excess from intrusive mafic underplating (Baird et al. 1995)
    std::vector<float> magmaShare;          // 0..1 surface molten fraction (1.0 in Hadean magma ocean)
    std::vector<float> geotherm;            // K/m crustal geothermal gradient
    std::vector<float> digFloor;            // m below surface (physical brittle-ductile limit)
    std::vector<float> cratonKeel;          // 0..1 advected depleted lithospheric keel / cratonization state (Jordan 1978)
    std::vector<std::array<float, 4>> surfaceGrainShares;       // normalized 4-class Wentworth (clay, silt, sand, gravel) felsic cover grain shares
    std::vector<std::array<float, 4>> basaltSurfaceGrainShares; // normalized 4-class Wentworth (clay, silt, sand, gravel) basalt cover grain shares
    bool operator==(const CrustState&) const = default;
};

} // namespace derivean::tectonics
