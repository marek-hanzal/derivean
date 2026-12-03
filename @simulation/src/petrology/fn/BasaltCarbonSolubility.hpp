#pragma once

namespace derivean::petrology {

// CO2 saturation capacity of basaltic melt in mol C per kg of silicate melt
// (Dixon et al. 1995; Duan & Zhang 2006; Pan, Holloway & Hervig 1991, credits/planet.md).
double basaltCarbonCapacityMolPerKg(double pressurePa);

// Fraction of bulk peridotite carbon extracted into batch partial melt (Rosenthal et al. 2015, credits/planet.md).
double batchMeltCarbonFraction(double melt);

} // namespace derivean::petrology
