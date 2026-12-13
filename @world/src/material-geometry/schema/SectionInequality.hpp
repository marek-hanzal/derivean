#pragma once

namespace derivean::world {
// The inward half-plane satisfies offset + horizontal * u + vertical * v >= 0.
// A zero triple denotes contact with the entire section.
struct SectionInequality {
    double offset;
    double horizontal;
    double vertical;
    double changePerMeter;
    // Rounding can represent a shared interface with a slightly different query plane.
    bool parallelCandidate = false;
};
} // namespace derivean::world
