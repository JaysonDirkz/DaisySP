/* Ported from Audio Library for Teensy, Ladder Filter
 * Copyright (c) 2021, Richard van Hoesel
 * Copyright (c) 2024, Infrasonic Audio LLC
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice, development funding notice, and this permission
 * notice shall be included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//-----------------------------------------------------------
// Huovilainen New Moog (HNM) model as per CMJ jun 2006
// Richard van Hoesel, v. 1.03, Feb. 14 2021
// v1.7 (Infrasonic/Daisy) add configurable filter mode
// v1.6 (Infrasonic/Daisy) removes polyphase FIR, uses 4x linear
//      oversampling for performance reasons
// v1.5 adds polyphase FIR or Linear interpolation
// v1.4 FC extended to 18.7kHz, max res to 1.8, 4x oversampling,
//      and a minor Q-tuning adjustment
// v.1.03 adds oversampling, extended resonance,
// and exposes parameters input_drive and passband_gain
// v.1.02 now includes both cutoff and resonance "CV" modulation inputs
// please retain this header if you use this code.
//-----------------------------------------------------------

#include "ladder.h"
#include "Utility/dsp.h"

using namespace daisysp;

static inline float fast_tanh(float x)
{
    // exactly -1 and 1 at the ends of this range
    x        = daisysp::fclamp(x, -3.0f, 3.0f);
    float x2 = x * x;
    return x * (27.0f + x2) / (27.0f + 9.0f * x2);
}

void LadderFilter::Init(float sample_rate)
{
    sample_rate_  = sample_rate;
    sr_int_recip_ = 1.0f / (sample_rate * kInterpolation);
    alpha_        = 1.0f;
    K_            = 1.0f;
    Fbase_        = 1000.0f;
    Qadjust_      = 1.0f;
    oldinput_     = 0.f;
    mode_         = FilterMode::LP24;

    SetPassbandGain(0.5f);
    SetInputDrive(0.5f);
    SetFreq(5000.f);
    SetRes(0.2f);
}

template <LadderFilter::FilterMode mode>
inline float LadderFilter::Run(float in)
{
    static constexpr float kNew = 0.76923077f; // 1.0 / 1.3
    static constexpr float kOld = 0.23076923f; // 0.3 / 1.3

    const float input  = in * drive_scaled_;
    const float alpha  = alpha_;
    const float direct = alpha * kNew;
    const float k      = K_ * Qadjust_;
    // u = x - (z - pbg * x) * k
    const float in_gain = 1.0f + pbg_ * k;
    const float step    = (oldinput_ - input) * kInterpolationRecip;

    float total = 0.0f, x = input;
    float s0 = z0_[0], s1 = z0_[1], s2 = z0_[2], s3 = z0_[3];
    float y1 = z1_[0], y2 = z1_[1], y3 = z1_[2], y4 = z1_[3];

#pragma GCC unroll 4
    for(int os = 0; os < kInterpolation; os++)
    {
        const float u = fast_tanh(x * in_gain - y4 * k);
        x += step;

        // Each stage is y += alpha * (kNew * in + kOld * previous in - y). What does not
        // depend on the new input goes first, for all stages side by side.
        const float r1 = y1 + alpha * (kOld * s0 - y1);
        const float r2 = y2 + alpha * (kOld * s1 - y2);
        const float r3 = y3 + alpha * (kOld * s2 - y3);
        const float r4 = y4 + alpha * (kOld * s3 - y4);
        y1             = r1 + direct * u;
        y2             = r2 + direct * y1;
        y3             = r3 + direct * y2;
        y4             = r4 + direct * y3;
        s0             = u;
        s1             = y1;
        s2             = y2;
        s3             = y3;

        // Weighted filter stage mixing to achieve selected response
        // as described in "Oscillator and Filter Algorithms for Virtual Analog Synthesis"
        // Välimäki and Huovilainen, Computer Music Journal, vol 60, 2006
        switch(mode)
        {
            case FilterMode::LP24: total += y4; break;
            case FilterMode::LP12: total += y2; break;
            case FilterMode::BP24: total += (y2 + y4) * 4.0f - y3 * 8.0f; break;
            case FilterMode::BP12: total += (y1 - y2) * 2.0f; break;
            case FilterMode::HP24:
                total += u + y4 - (y1 + y3) * 4.0f + y2 * 6.0f;
                break;
            case FilterMode::HP12: total += u + y2 - y1 * 2.0f; break;
        }
    }
    z0_[0]    = s0;
    z0_[1]    = s1;
    z0_[2]    = s2;
    z0_[3]    = s3;
    z1_[0]    = y1;
    z1_[1]    = y2;
    z1_[2]    = y3;
    z1_[3]    = y4;
    oldinput_ = input;
    return total * kInterpolationRecip;
}

float LadderFilter::Process(float in)
{
    switch(mode_)
    {
        case FilterMode::LP24: return Run<FilterMode::LP24>(in);
        case FilterMode::LP12: return Run<FilterMode::LP12>(in);
        case FilterMode::BP24: return Run<FilterMode::BP24>(in);
        case FilterMode::BP12: return Run<FilterMode::BP12>(in);
        case FilterMode::HP24: return Run<FilterMode::HP24>(in);
        case FilterMode::HP12: return Run<FilterMode::HP12>(in);
        default: return 0.0f;
    }
}

__attribute__((optimize("unroll-loops"))) void
LadderFilter::ProcessBlock(float* buf, size_t size)
{
    for(size_t i = 0; i < size; i++)
    {
        buf[i] = Process(buf[i]);
    }
}

void LadderFilter::SetFreq(float freq)
{
    Fbase_ = freq;
    compute_coeffs(freq);
}

void LadderFilter::SetRes(float res)
{
    // maps resonance = 0->1 to K = 0 -> 4
    res = daisysp::fclamp(res, 0.0f, kMaxResonance);
    K_  = 4.0f * res;
}

void LadderFilter::SetPassbandGain(float pbg)
{
    pbg_ = daisysp::fclamp(pbg, 0.0f, 0.5f);
    SetInputDrive(drive_);
}

void LadderFilter::SetInputDrive(float odrv)
{
    drive_ = daisysp::fmax(odrv, 0.0f);
    if(drive_ > 1.0f)
    {
        drive_ = fmin(drive_, 4.0f);
        // max is 4 when pbg = 0, and 2.5 when pbg is 0.5
        drive_scaled_ = 1.0f + (drive_ - 1.0f) * (1.0f - pbg_);
    }
    else
    {
        drive_scaled_ = drive_;
    }
}

void LadderFilter::compute_coeffs(float freq)
{
    freq      = daisysp::fclamp(freq, 5.0f, sample_rate_ * 0.425f);
    float wc  = freq * 2.0f * PI_F * sr_int_recip_;
    float wc2 = wc * wc;
    alpha_    = 0.9892f * wc - 0.4324f * wc2 + 0.1381f * wc * wc2
             - 0.0202f * wc2 * wc2;
    //Qadjust = 1.0029f + 0.0526f * wc - 0.0926 * wc2 + 0.0218* wc * wc2;
    Qadjust_ = 1.006f + 0.0536f * wc - 0.095f * wc2 - 0.05f * wc2 * wc2;
    // revised hfQ (rvh - feb 14 2021)
}
