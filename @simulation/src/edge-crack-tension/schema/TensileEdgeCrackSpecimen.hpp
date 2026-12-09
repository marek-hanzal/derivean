#pragma once

namespace derivean::simulation::edgeCrackTension {

struct TensileEdgeCrackSpecimen {
    double thicknessMeters;
    double frontWidthMeters;
    double startingDepthFraction;
    double planeStrainModulusPascals;
    double toughnessPascalRootMeters;
};

} // namespace derivean::simulation::edgeCrackTension
