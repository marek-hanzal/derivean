#pragma once

float computeOneMinusExpMinusXGpu(float x) {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x < 0.0625) {
        return x * (1.0 - x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0)))));
    }
    return 1.0 - exp(-x);
}

// Evaluates -ln(1 - fraction) without catastrophic cancellation for small fraction in [0, 1).
float computeNegativeLogarithmOneMinusFractionGpu(float fraction) {
    if (fraction <= 0.0) {
        return 0.0;
    }
    if (fraction < 0.0625) {
        return fraction *
            (1.0 + fraction *
                (0.5 + fraction *
                    ((1.0 / 3.0) + fraction *
                        (0.25 + fraction * (0.2 + fraction * (1.0 / 6.0))))));
    }
    return -log(max(1.0 - fraction, 1.0e-30));
}
