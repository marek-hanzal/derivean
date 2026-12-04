#pragma once

#include "geomorphology/type/MacroDiagnostics.hpp"

namespace derivean::geomorphology {

// Connected mountain-belt geometry, fabric provenance shares, and multi-scale relief / Nyquist sensors.
OrogenBasinDiag measureOrogensAndBasins(const MacroDiagInput& input, bool hasOcean);

// Bimodal elevation modes, Tackley (2000) plateness P1, toroidal/poloidal ratio, oceanic age-depth
// correlation, mantle spherical-harmonic power, and local per-cell pileup extrema.
TectonicCrustDiag measureTectonicDiagnostics(const MacroDiagInput& input, bool hasOcean);

// Computes the unified emergent macro-geomorphology diagnostic snapshot.
MacroDiagnostics measureMacroDiagnostics(const MacroDiagInput& input);

// Evaluates automated acceptance & regression gates for the requested validation profile.
MacroGateResult checkMacroDiagnostics(const MacroDiagnostics& diag, MacroGateProfile profile);

// Prints a compact, structured summary of emergent macro-geomorphology diagnostics.
void printMacroDiagnostics(const MacroDiagnostics& diag, const MacroGateResult* gate = nullptr);

} // namespace derivean::geomorphology
