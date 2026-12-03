#pragma once

namespace derivean::sim {

struct ArcFractionation {
    double liquidShare{}; // dry silicate mass left as extractable felsic liquid
    double extractKelvin{};
    double earlyCumulateShare{}; // fraction of dry parent mass in the early cumulate assemblage
    double waterPerDryMass{};    // kg dissolved H2O per kg of dry parent at the hydrous endpoint
    double deepCumulateShare{};  // deep assemblage subset, as a fraction of the dry parent
};

ArcFractionation arcFractionation(double pressurePa);

} // namespace derivean::sim
