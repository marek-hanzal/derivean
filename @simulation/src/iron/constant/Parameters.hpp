#pragma once
#include "iron/schema/Branch.hpp"

namespace derivean::simulation::iron {
// Dorogokupets et al. (2017), Table 1, converted to SI. See docs/iron.md and docs/credits.md#pure-iron-equilibrium.
inline constexpr double molarMassKilograms = 0.055845;
inline constexpr double gasConstantJoulesPerMoleKelvin = 8.31451;
inline constexpr double minimumTemperatureKelvin = 298.15;
inline constexpr Branch bodyCentered{
    Phase::bodyCenteredCubic, 0., 7.092e-6, minimumTemperatureKelvin, 164.e9, 5.50, 303., 1.736, 1.125, 198.e-6, 1.};
inline constexpr Branch faceCentered{Phase::faceCenteredCubic,
                                     4470.,
                                     6.9285e-6,
                                     minimumTemperatureKelvin,
                                     146.2e9,
                                     4.67,
                                     222.5,
                                     2.203,
                                     0.01,
                                     198.e-6,
                                     0.5};
inline constexpr Branch hexagonal{Phase::hexagonalClosePacked,
                                  4500.,
                                  6.8175e-6,
                                  minimumTemperatureKelvin,
                                  148.e9,
                                  5.86,
                                  227.,
                                  2.20,
                                  0.01,
                                  126.e-6,
                                  -0.83};
inline constexpr Branch liquid{Phase::liquid, -100204., 7.957e-6, 1811.,   83.7e9, 5.97,
                               263.,          2.033,    1.168,    198.e-6, 0.884};
} // namespace derivean::simulation::iron
