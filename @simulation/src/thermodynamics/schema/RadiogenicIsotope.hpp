#pragma once

namespace derivean::simulation::thermodynamics {

// Long-lived radiogenic heat-producing isotope species calibrated at a reference planetary age.
// Specific heat production rate at elapsed age t (seconds) is:
//   H(t) = presentHeatProductionWattsPerKilogram * exp(decayConstant * (referenceAgeSeconds - t)),
// where decayConstant = ln(2) / halfLifeSeconds.
// See Turcotte & Schubert (2014) Table 4.2 in docs/credits.md#planetary-thermal-evolution-v6.
struct RadiogenicIsotope {
    double presentHeatProductionWattsPerKilogram = 0.0;
    double halfLifeSeconds = 0.0;
};

} // namespace derivean::simulation::thermodynamics
