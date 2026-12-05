#pragma once

namespace derivean::petrology {

struct ArcCornerFlow {
    double solidM3{};       // one-way mantle volume crossing the subarc section
    double coreDepthM{};   // measured down from the stationary wedge roof
    double thermalShare{}; // core temperature contrast relative to the arriving mantle
};

// Circular-arc terminal tangent dip at the volcanic arc for a slab bending from horizontal
// at the trench through chord dip `chordDipRad` (Syracuse & Abers 2006; Lallemand et al. 2005):
// delta_wedge = min(SlabMaxDipRad, 2 * clamp(chordDipRad, SlabMinDipRad, SlabMaxDipRad)).
double subArcWedgeDipRad(double chordDipRad);

// Analytic mantle-wedge corner flow (McKenzie 1969; England & Wilkins 2004, credits/planet.md).
// When dipRad > 0, evaluates corner flow at mantle-wedge dip angle `dipRad` (bounded to
// [SlabMinDipRad, SlabMaxDipRad]) and trench-to-arc slab path `arcPathM` (defaulting to
// H_arc / sin(dipRad) for a straight slab); otherwise uses the Syracuse & Abers (2006)
// baseline circular-arc terminal tangent (~47.46 deg) over SlabArcPathM (248.5 km).
ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears,
                            double dipRad = -1.0, double arcPathM = -1.0);

} // namespace derivean::petrology
