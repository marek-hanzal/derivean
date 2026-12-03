#pragma once

namespace derivean::radiation {

double radiativeSkinKelvin(double absorbedShortwave);

// Thermal flux to space (W/m²) at Earth gravity. The total surface water
// column includes condensed water in the grid's equivalent partial-pressure units.
double planetLongwave(double surfaceKelvin, double waterPartialPa, double carbonPartialPa,
                      double waterColumnPa, double stratosphereKelvin);

} // namespace derivean::radiation
