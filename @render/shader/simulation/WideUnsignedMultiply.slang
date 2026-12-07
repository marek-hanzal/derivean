#pragma once

void multiplyUnsigned32x32To64Gpu(uint firstFactor, uint secondFactor, out uint productHigh, out uint productLow) {
    const uint firstLow = firstFactor & 0xFFFFu;
    const uint firstHigh = firstFactor >> 16u;
    const uint secondLow = secondFactor & 0xFFFFu;
    const uint secondHigh = secondFactor >> 16u;

    const uint lowLow = firstLow * secondLow;
    const uint lowHigh = firstLow * secondHigh;
    const uint highLow = firstHigh * secondLow;
    const uint highHigh = firstHigh * secondHigh;

    const uint middleLow = (lowLow >> 16u) + (lowHigh & 0xFFFFu) + (highLow & 0xFFFFu);
    productLow = (lowLow & 0xFFFFu) | (middleLow << 16u);
    productHigh = highHigh + (lowHigh >> 16u) + (highLow >> 16u) + (middleLow >> 16u);
}
