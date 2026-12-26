// Emulated 64-bit unsigned integer arithmetic and SplitMix64 lattice hashing (zero int64 GPU capability flags;
// integer hash stream is bit-exact with CPU EvaluateMagmaCrustVoronoi.cpp across Metal and DXIL sm_6_2; unit float
// conversion uses the top 24 bits matching IEEE-754 float32 mantissa precision).
#pragma once

uint2 addMagmaUint64(uint2 firstValue, uint2 secondValue) {
    const uint lowSum = firstValue.x + secondValue.x;
    const uint carry = lowSum < firstValue.x ? 1u : 0u;
    return uint2(lowSum, firstValue.y + secondValue.y + carry);
}

uint2 subtractMagmaUint64(uint2 firstValue, uint2 secondValue) {
    const uint lowDifference = firstValue.x - secondValue.x;
    const uint borrow = firstValue.x < secondValue.x ? 1u : 0u;
    return uint2(lowDifference, firstValue.y - secondValue.y - borrow);
}

uint2 multiplyMagmaUint64(uint2 firstValue, uint2 secondValue) {
    const uint firstLow = firstValue.x & 0xFFFFu, firstHigh = firstValue.x >> 16u;
    const uint secondLow = secondValue.x & 0xFFFFu, secondHigh = secondValue.x >> 16u;
    const uint product00 = firstLow * secondLow;
    const uint product01 = firstLow * secondHigh;
    const uint product10 = firstHigh * secondLow;
    const uint product11 = firstHigh * secondHigh;
    const uint middle = (product00 >> 16u) + (product01 & 0xFFFFu) + (product10 & 0xFFFFu);
    const uint resultLow = (product00 & 0xFFFFu) | (middle << 16u);
    const uint resultHigh =
        product11 + (product01 >> 16u) + (product10 >> 16u) + (middle >> 16u) + firstValue.x * secondValue.y +
        firstValue.y * secondValue.x;
    return uint2(resultLow, resultHigh);
}

uint2 shiftRightMagmaUint64(uint2 value, uint shiftBits) {
    return uint2((value.x >> shiftBits) | (value.y << (32u - shiftBits)), value.y >> shiftBits);
}

uint2 signedIntToMagmaUint64(int signedValue) {
    return uint2(asuint(signedValue), signedValue < 0 ? 0xFFFFFFFFu : 0u);
}

uint2 advanceMagmaSplitMix64(uint2 state) {
    state = addMagmaUint64(state, uint2(0x7F4A7C15u, 0x9E3779B9u));
    state = multiplyMagmaUint64(state ^ shiftRightMagmaUint64(state, 30u), uint2(0x1CE4E5B9u, 0xBF58476Du));
    state = multiplyMagmaUint64(state ^ shiftRightMagmaUint64(state, 27u), uint2(0x133111EBu, 0x94D049BBu));
    return state ^ shiftRightMagmaUint64(state, 31u);
}

float3 magmaHashToSignedTriple(uint2 bits) {
    const float inverseChannel = 2.0 / 2097151.0;
    const uint channelZero = bits.x & 0x1FFFFFu;
    const uint channelOne = ((bits.x >> 21u) | (bits.y << 11u)) & 0x1FFFFFu;
    const uint channelTwo = (bits.y >> 10u) & 0x1FFFFFu;
    return float3(float(channelZero), float(channelOne), float(channelTwo)) * inverseChannel - 1.0;
}

float magmaHashToUnitFloat(uint2 bits) {
    return float(bits.y >> 8u) * (1.0 / 16777216.0);
}
