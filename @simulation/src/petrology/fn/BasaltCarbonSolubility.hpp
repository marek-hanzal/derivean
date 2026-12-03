#pragma once

namespace derivean::petrology {

// CO2 saturation capacity of basaltic melt in mol C per kg of silicate melt
// (Dixon et al. 1995; Duan & Zhang 2006; Pan, Holloway & Hervig 1991, credits/planet.md).
double basaltCarbonCapacityMolPerKg(double pressurePa);

} // namespace derivean::petrology
