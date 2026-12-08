#pragma once

namespace derivean::simulation::elasticCompression {

struct AxialCompressionResponse {
    double compressiveStressPascals;
    double compressiveStrain;
    double shorteningMeters;
    double elasticEnergyJoules;
};

} // namespace derivean::simulation::elasticCompression
