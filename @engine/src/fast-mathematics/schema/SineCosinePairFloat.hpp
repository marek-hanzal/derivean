// Paired single-precision sine and cosine output from bit-exact fast trigonometry.
#pragma once

namespace derivean::engine::fastMathematics {

struct SineCosinePairFloat {
    float sine = 0.0f;
    float cosine = 1.0f;
};

} // namespace derivean::engine::fastMathematics
