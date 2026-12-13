#pragma once

#include "isostasy/schema/IsostaticColumn.hpp"
#include "isostasy/schema/IsostaticProfile.hpp"

#include <optional>

namespace derivean::simulation::planet {

// First-order pressure excess on a common sphere below both displaced interfaces.
// Both displacements are positive outwards. A downward root has negative displacement.
[[nodiscard]] std::optional<double> compensationPressurePascals(const IsostaticProfile& profile,
                                                                double basalDisplacementMeters, double heightMeters);

// Area at the reference surface. Subtract the initial stock of each layer in counts
// before converting either difference to kilograms. Both layers share one solid angle.
[[nodiscard]] std::optional<IsostaticColumn> isostaticColumn(const IsostaticProfile& profile,
                                                             double cellAreaSquareMeters,
                                                             double basalMassChangeKilograms,
                                                             double surfaceMassChangeKilograms);

} // namespace derivean::simulation::planet
