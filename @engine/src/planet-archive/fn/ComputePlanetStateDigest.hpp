#pragma once

#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::planetArchive {

// Computes a deterministic, run-identity-independent SHA-256 fingerprint of the committed planet physical state
// (seed, initialization version, matter revision, clock, Voronoi cell geometry, energies, components, and crustal
// surface state). Used to cryptographically bind .sflow sidecars to the exact planet archive they belong to.
[[nodiscard]] Sha256Digest computePlanetStateDigest(const planetRun::Snapshot& planetSnapshot) noexcept;

} // namespace derivean::engine::planetArchive
