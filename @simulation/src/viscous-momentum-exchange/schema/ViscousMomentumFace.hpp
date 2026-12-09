#pragma once

namespace derivean::simulation::viscousMomentumExchange {

struct ViscousMomentumFace {
    double firstMassKilograms;
    double secondMassKilograms;
    double areaSquareMeters;
    double centroidSeparationMeters;
    double dynamicViscosityPascalSeconds;
};

} // namespace derivean::simulation::viscousMomentumExchange
