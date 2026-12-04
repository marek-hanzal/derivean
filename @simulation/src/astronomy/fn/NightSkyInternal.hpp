#pragma once

#include "astronomy/type/NightSky.hpp"

#include <cstdint>
#include <vector>

namespace derivean::astronomy {

double wrapPi(double rad);
double solveKepler(double meanAnomaly, double e);
geometry::Vec3 orbitalToEcliptic(double xp, double yp, double argP, double inc, double node);
double planetMagnitude(uint8_t id, double r, double delta, double phaseDeg);
void evalCometOrbit(double q, double e, double inc, double argP, double node, double dtDays,
                    geometry::Vec3& helioPos, geometry::Vec3& helioVelDir);
void pushCometIfVisible(uint8_t id, const geometry::Vec3& helioPos, const geometry::Vec3& helioVelDir,
                        const geometry::Vec3& earthHelio, double h0, double slopeN,
                        double precession, double rotation, std::vector<CometBody>& out);

} // namespace derivean::astronomy
