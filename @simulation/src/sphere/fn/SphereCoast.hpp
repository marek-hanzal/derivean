#pragma once

namespace derivean::sim {

class Workers;
struct SpherePlanet;

// Retreat and subaqueous deposition on the committed marine shoreline.
void erodeSphereCoasts(SpherePlanet& planet, double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
