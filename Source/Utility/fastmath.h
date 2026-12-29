/*
Copyright (c) 2026 Jason Dirkx

Use of this source code is governed by an MIT-style
license that can be found in the LICENSE file or at
https://opensource.org/licenses/MIT.
*/

/** Fast replacements for the libm calls in per-sample code.

    powf, sinf, cosf, tanf and atanf cost roughly 100 to 500 cycles each on a Cortex-M7;
    the functions below cost 10 to 30. They are polynomials (minimax fits) with an
    error at the level of single precision rounding (about 1e-7), so results
    differ from libm by no more than a few units in the last place.
*/
#pragma once
#ifndef DSY_FASTMATH_H
#define DSY_FASTMATH_H
#include <cmath>
#include <cstdint>
#include <cstring>

namespace daisysp
{
/** 2^x. Clamped to the range of normal floats; relative error about 1e-7.
    Exact for whole numbers. */
inline float FastExp2(float x)
{
    if(!(x > -126.0f))
        x = -126.0f;
    if(x > 127.0f)
        x = 127.0f;
    const float whole = __builtin_floorf(x + 0.5f);
    const float f     = x - whole;
    const float f2    = f * f;
    const float r     = (1.0f + 0.693147215f * f)
                    + f2
                          * ((0.240222346f + 0.0555030836f * f)
                             + f2 * (0.00967187506f + 0.0013407259f * f));
    int32_t bits;
    memcpy(&bits, &r, sizeof(bits));
    bits += static_cast<int32_t>(whole) * (1 << 23);
    float out;
    memcpy(&out, &bits, sizeof(out));
    return out;
}

/** e^x */
inline float FastExp(float x)
{
    return FastExp2(1.44269504f * x);
}

/** sin(2 * pi * x) for x in -0.25 to 0.25 (a quarter turn either way) */
inline float FastSinQuarter(float x)
{
    const float x2 = x * x;
    const float x4 = x2 * x2;
    return x
           * ((6.28318516f - 41.341655f * x2)
              + x4 * ((81.6010041f - 76.5497823f * x2) + x4 * 39.536706f));
}

/** sin(2 * pi * turns), for any phase. One turn is 1.0.
    Written as sin(quarter - distance to the top of the wave), which needs no branches. */
inline float FastSinTurns(float turns)
{
    const float x = turns - 0.25f;
    return FastSinQuarter(
        0.25f - __builtin_fabsf(x - __builtin_floorf(x + 0.5f)));
}

/** cos(2 * pi * turns), for any phase.
    1 - 2 sin^2 keeps full precision around 0, where filter coefficients need it. */
inline float FastCosTurns(float turns)
{
    const float s = FastSinTurns(0.5f * turns);
    return 1.0f - 2.0f * s * s;
}

/** sin(x), x in radians */
inline float FastSin(float x)
{
    return FastSinTurns(x * 0.159154943f);
}

/** sin(pi * f) and cos(pi * f) for f from 0 to 0.5: the parts of tan(pi * f), so
    that a caller can fold the division into its own. */
inline void FastTanParts(float f, float& s, float& c)
{
    s = FastSinQuarter(0.5f * f);
    c = FastSinQuarter(0.25f - 0.5f * f);
}

/** atan(x) for x from 0 to 0.5 */
inline float FastAtanHalf(float x)
{
    const float x2 = x * x;
    const float x4 = x2 * x2;
    return x
           * ((0.999999482f - 0.333290356f * x2)
              + x4 * ((0.198992998f - 0.133011455f * x2) + x4 * 0.0664608742f));
}

/** 1 - e^-x for x >= 0: the coefficient of a one pole filter. Precise for small x,
    where 1 - expf(-x) loses most of its digits. */
inline float FastOneMinusExpNeg(float x)
{
    if(x < 0.125f)
        return x
               * (1.0f
                  - x
                        * (0.5f
                           - x * (0.166666667f - x * (0.0416666667f - x * 0.00833333333f))));
    return 1.0f - FastExp(-x);
}

/** Largest value of FastRand() */
static constexpr float kFastRandMax = 2147483647.0f;

/** State of FastRand(), to start it at a chosen point */
inline uint64_t& FastRandState()
{
    static uint64_t state = 1;
    return state;
}

/** Random integer from 0 to 2^31 - 1: the same generator as rand() in newlib, without
    the function call and the per-thread lookup. */
inline int32_t FastRand()
{
    uint64_t& state = FastRandState();
    state           = state * 6364136223846793005ULL + 1ULL;
    return static_cast<int32_t>((state >> 32) & 0x7fffffff);
}

} // namespace daisysp
#endif
