#pragma once

namespace derivean::hydrology {

struct RiverSection {
    double leftRun{}, rightRun{};   // horizontal distances from the bed to the banks, m
    double leftRise{}, rightRise{}; // bank heights above the bed, m
    double slope{};                 // longitudinal energy slope, m/m
};

struct RiverSectionFlow {
    double depthM{}, speedMps{}, dischargeM3ps{};
};

// A discharge beyond the channel capacity returns the flow at the lower bank.
RiverSectionFlow solveRiverSection(const RiverSection& section, double dischargeM3ps);
// Evaluate a prescribed stage up to the lower bank. A flat section can hold still water.
RiverSectionFlow riverSectionAtDepth(const RiverSection& section, double depthM);
// Liquid beneath a flat stage over a triangular bank face, limited to its bank height.
double riverBankVolume(double areaM2, double riseM, double depthM);

} // namespace derivean::hydrology
