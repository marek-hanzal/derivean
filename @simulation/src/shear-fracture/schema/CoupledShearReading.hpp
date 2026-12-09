#pragma once

#include "shear-fracture/constant/MaximumCoupledShearContacts.hpp"
#include "shear-fracture/schema/ShearContactReading.hpp"
#include "shear-fracture/schema/ShearWork.hpp"

namespace derivean::simulation::shearFracture {

struct CoupledShearReading {
    std::array<ShearContactReading, maximumCoupledShearContacts> contacts{};
    double supportOffsetMeters = 0.0;
    double neighborShallowStressChangeAtPrimaryFracturePascals = 0.0;
    ShearWork work{};

    bool operator==(const CoupledShearReading&) const = default;
};

} // namespace derivean::simulation::shearFracture
