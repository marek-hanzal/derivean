#pragma once

namespace derivean::simulation::crustEvolution {

// Per-cell recycled silicate masses returned from molten crust (phi_crust > 0.40) to the local upper mantle.
struct LocalCrustRemeltingSummary {
    double recycledBasaltKilograms = 0.0;
    double recycledContinentalKilograms = 0.0;
    double recycledSedimentKilograms = 0.0;
};

} // namespace derivean::simulation::crustEvolution
