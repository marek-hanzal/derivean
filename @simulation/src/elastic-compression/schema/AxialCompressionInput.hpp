#pragma once

namespace derivean::simulation::elasticCompression {

struct AxialCompressionInput {
    double unloadedLengthMeters;
    double crossSectionSquareMeters;
    double youngModulusPascals;
    double compressiveForceNewtons;
};

} // namespace derivean::simulation::elasticCompression
