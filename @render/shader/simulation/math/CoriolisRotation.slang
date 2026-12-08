#pragma once

// The Direct3D sine/cosine absolute error bound can swamp a live Coriolis angle.
// At |angle| <= 0.01 rad the Maclaurin truncation errors are at most 8.34e-11 relative
// for sine (angle^4 / 120, with zero evaluated exactly) and 4.17e-10 absolute for cosine
// (angle^4 / 24), both below binary32 rounding. See DLMF §4.19.1–2 and docs/credits.md.
void computeCoriolisRotationCoefficients(float angleRadians, out float cosineAngle, out float sineAngle) {
    if (abs(angleRadians) <= 0.01) {
        const float angleSquared = angleRadians * angleRadians;
        cosineAngle = 1.0 - 0.5 * angleSquared;
        sineAngle = angleRadians * (1.0 - angleSquared / 6.0);
    } else {
        cosineAngle = cos(angleRadians);
        sineAngle = sin(angleRadians);
    }
}
