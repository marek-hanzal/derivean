#pragma once

namespace derivean::engine::mesoscaleIncision {

// Single data-driven constitutive material row evaluated uniformly across all solid constituent species.
// Zero material-specific C++ branches: all physical horizon properties are derived from mass/volume-weighted
// mixtures of these constitutive rows (Stock & Montgomery 1999; Sklar & Dietrich 2001; Sclater & Christie 1980;
// Morse & Mackenzie 1990; Carman 1937; Bear 1972; docs/credits.md).
struct ConstituentMaterialPropertyRow {
    double solidGrainDensityKilogramsPerCubicMeter = 2'650.0;
    double massConversionFactorFromStoredSpecies = 1.0;
    double characteristicGrainDiameterMeters = 1.0e-4;
    double intrinsicErodibilityFactor = 1.0;
    double intrinsicCompetenceFraction = 0.5;
    double cementationSensitivityFraction = 0.5;
};

} // namespace derivean::engine::mesoscaleIncision
