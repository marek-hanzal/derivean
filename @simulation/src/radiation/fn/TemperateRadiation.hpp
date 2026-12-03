#pragma once

namespace derivean::radiation {

// Clear-sky outgoing longwave flux in W/m², for the 1 bar N₂ reference column.
// Water is the pressure equivalent of the available surface water inventory.
double temperateLongwave(double surfaceKelvin, double stratosphereKelvin,
                         double waterColumnPa, double carbonPartialPa);

} // namespace derivean::radiation
