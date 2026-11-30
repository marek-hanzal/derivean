#pragma once

#include <cstddef>

namespace derivean::sim {

struct SpherePlanet;

struct SphereSinkingLoad {
    double sedimentShare{}; // each sinking layer's fraction inside the conductive lid
    double basaltShare{};
    double residueShare{};
    double excessKgM2{};    // attached layers and cold root relative to displaced mantle (surface densities)
    double thermalExcessKgM2{}; // component of excess carried by the cold mantle root
    double eclogiteExcessKgM2{}; // deep subduction excess mass after basalt -> eclogite densification
    bool continental{};     // buoyant felsic crust that resists subduction (Cloos 1993)
};

struct SphereColumnLoad {
    double crustM;
    double airyM;       // m relative to background mantle at the same pressure
    double potential;   // J/m² relative to a mantle column of the same mass
    double sinkingLidM;  // m of conductive lid attached to sinking layers
    double basaltBaseM;  // depth to the base of the solid basalt layer
    double basaltBaseLoadKgM2; // rock above that base, excluding air and water
    SphereSinkingLoad sinking;
};

SphereColumnLoad sphereColumnLoadAt(const SpherePlanet& planet, std::size_t cell);

} // namespace derivean::sim
