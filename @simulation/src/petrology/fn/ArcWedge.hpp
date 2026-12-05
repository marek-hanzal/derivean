#pragma once

namespace derivean::petrology {

struct ArcCornerFlow {
    double solidM3{};       // one-way mantle volume crossing the subarc section
    double coreDepthM{};   // measured down from the stationary wedge roof
    double thermalShare{}; // core temperature contrast relative to the arriving mantle
};

// DeRivean circular-arc slab-bending geometry (modeling choice separate from Syracuse & Abers 2006
// slab-shape dips and Lallemand et al. 2005 shallow/deep dip compilations): a circular arc tangent
// to horizontal at the trench with chord dip `chordDipRad` reaches terminal tangent dip
// delta_wedge = min(SlabMaxDipRad, 2 * clamp(chordDipRad, SlabMinDipRad, SlabMaxDipRad)).
double subArcWedgeDipRad(double chordDipRad);

// Analytic planar mantle-wedge corner flow (McKenzie 1969; England & Wilkins 2004 §3.2 & Eq. A47,
// credits/planet.md). Evaluates corner flow at mantle-wedge dip angle `dipRad` (bounded to
// [SlabMinDipRad, SlabMaxDipRad]; defaults to subArcWedgeDipRad(SlabDefaultDipRad)) and radial
// distance `wedgeDistanceM` measured from the mantle-wedge corner at the base of the overriding
// plate (defaulting to planar wedge length `apertureM / sin(dipRad)`).
ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears,
                            double dipRad = -1.0, double wedgeDistanceM = -1.0);

} // namespace derivean::petrology
