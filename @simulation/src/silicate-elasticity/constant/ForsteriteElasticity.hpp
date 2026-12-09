#pragma once

namespace derivean::simulation::silicateElasticity {

// Anderson & Isaak (1995), Table 18. Isotropic ambient-pressure forsterite aggregate at 1200 K.
inline constexpr double forsteriteAdiabaticBulkModulusPascalsAt1200Kelvin = 112.9e9;
inline constexpr double forsteriteShearModulusPascalsAt1200Kelvin = 68.6e9;
inline constexpr double forsteriteYoungModulusPascalsAt1200Kelvin =
    9.0 * forsteriteAdiabaticBulkModulusPascalsAt1200Kelvin * forsteriteShearModulusPascalsAt1200Kelvin /
    (3.0 * forsteriteAdiabaticBulkModulusPascalsAt1200Kelvin + forsteriteShearModulusPascalsAt1200Kelvin);

inline constexpr double forsteritePoissonRatioAt1200Kelvin =
    (3.0 * forsteriteAdiabaticBulkModulusPascalsAt1200Kelvin - 2.0 * forsteriteShearModulusPascalsAt1200Kelvin) /
    (2.0 * (3.0 * forsteriteAdiabaticBulkModulusPascalsAt1200Kelvin + forsteriteShearModulusPascalsAt1200Kelvin));

} // namespace derivean::simulation::silicateElasticity
