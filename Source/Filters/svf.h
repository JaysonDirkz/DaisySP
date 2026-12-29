/*
Copyright (c) 2020 Electrosmith, Corp

Use of this source code is governed by an MIT-style
license that can be found in the LICENSE file or at
https://opensource.org/licenses/MIT.
*/

#pragma once
#ifndef DSY_SVF_H
#define DSY_SVF_H

#include "Utility/dsp.h"

namespace daisysp
{
/**      Double Sampled, Stable State Variable Filter

Credit to Andrew Simper from musicdsp.org

This is his "State Variable Filter (Double Sampled, Stable)"

Additional thanks to Laurent de Soras for stability limit, and 
Stefan Diedrichsen for the correct notch output

Ported by: Stephen Hensley
*/
class Svf
{
  public:
    Svf() {}
    ~Svf() {}
    /** Initializes the filter
        float sample_rate - sample rate of the audio engine being run, and the frequency that the Process function will be called.
    */
    void Init(float sample_rate);


    /** 
        Process the input signal, updating all of the outputs.
    */
    void Process(float in);


    /** sets the frequency of the cutoff frequency. 
        f must be between 0.0 and sample_rate / 3
    */
    void SetFreq(float f);

    /** sets the resonance of the filter.
        Must be between 0.0 and 1.0 to ensure stability.
    */
    void SetRes(float r);

    /** sets the drive of the filter 
        affects the response of the resonance of the filter
    */
    void SetDrive(float d);
    /** lowpass output
        \return low pass output of the filter
    */
    inline float Low() { return out_low_; }
    /** highpass output
        \return high pass output of the filter
    */
    inline float High() { return out_high_; }
    /** bandpass output
        \return band pass output of the filter
    */
    inline float Band() { return out_band_; }
    /** notchpass output
        \return notch pass output of the filter
    */
    inline float Notch() { return out_notch_; }
    /** peak output
        \return peak output of the filter
    */
    inline float Peak() { return out_peak_; }

    /** Process(), for callers that need one output only: skips the bookkeeping for the others.
        \return the output of that name
    */
    inline float ProcessLow(float in)
    {
        Pass(in, freq_, keep_, drive_, low_, band_);
        const float first = low_;
        Pass(in, freq_, keep_, drive_, low_, band_);
        return 0.5f * (first + low_);
    }
    inline float ProcessBand(float in)
    {
        Pass(in, freq_, keep_, drive_, low_, band_);
        const float first = band_;
        Pass(in, freq_, keep_, drive_, low_, band_);
        return 0.5f * (first + band_);
    }
    /** Band output, with the low output through `low` */
    inline float ProcessBandLow(float in, float& low)
    {
        Pass(in, freq_, keep_, drive_, low_, band_);
        const float first_band = band_, first_low = low_;
        Pass(in, freq_, keep_, drive_, low_, band_);
        low = 0.5f * (first_low + low_);
        return 0.5f * (first_band + band_);
    }
    inline float ProcessHigh(float in)
    {
        float first, second;
        Pass(in, freq_, damp_, drive_, low_, first, band_);
        Pass(in, freq_, damp_, drive_, low_, second, band_);
        return 0.5f * (first + second);
    }

    /** SetFreq() and SetRes() in one, for per-sample modulation.
        \param f frequency in cycles per sample (Hz / sample rate), up to 1/3
        \param r resonance, 0 to 1
    */
    inline void SetNormalized(float f, float r)
    {
        res_   = fclamp(r, 0.f, 1.f);
        freq_  = Coefficient(f);
        damp_  = Damping(freq_, res_);
        keep_  = Keep(freq_, damp_);
        drive_ = pre_drive_ * res_;
    }

    /** The same for the frequency only */
    inline void SetNormalizedFreq(float f)
    {
        freq_ = Coefficient(f);
        damp_ = Damping(freq_, res_);
        keep_ = Keep(freq_, damp_);
    }

    /** 2 sin(pi * f / 2), for f in cycles per sample, limited to 1/3: twice the sample
        rate because of the double sampling. A series is exact here, the angle is small. */
    static inline float Coefficient(float f)
    {
        const float x  = 0.5f * fclamp(f, 0.0f, 1.0f / 3.0f);
        const float x2 = x * x;
        return x
               * ((6.28318531f - 10.3354247f * x2)
                  + (x2 * x2) * (5.10017039f - 1.18943437f * x2));
    }

    /** 2 (1 - res^(1/4)), limited for stability. That limit only counts above a
        coefficient of 0.828, so the division is rare. */
    static inline float Damping(float freq, float res)
    {
        float damp = res < 1.0f ? 2.0f - 2.0f * fsqrt(fsqrt(res)) : 0.0f;
        if(freq > 0.828f)
            damp = fmin(damp, 2.0f / freq - freq * 0.5f);
        return damp;
    }

    /** One pass of the filter. The drive term is limited: without that a loud signal at
        a high frequency makes the cube run away, to infinity and then NaN for good. */
    static inline void Pass(float  in,
                            float  freq,
                            float  damp,
                            float  drive,
                            float& low,
                            float& high,
                            float& band)
    {
        const float notch = in - damp * band;
        low += freq * band;
        high = notch - low;
        band = (freq * high + band) - fmin(drive * band * band, kMaxDrive) * band;
    }

    /** The same pass without the high output, in fewer steps. Filled in, the band
        becomes band * (1 - freq * damp - freq^2 - drive term) + freq * (in - low);
        keep is the constant part of that first factor. */
    static inline void Pass(float  in,
                            float  freq,
                            float  keep,
                            float  drive,
                            float& low,
                            float& band)
    {
        const float push = in - low;
        low += freq * band;
        band = (keep - fmin(drive * (band * band), kMaxDrive)) * band
               + freq * push;
    }
    static inline float Keep(float freq, float damp)
    {
        return 1.0f - freq * (damp + freq);
    }

  private:
    static constexpr float kMaxDrive = 1.0f;


    float sr_, fc_, res_, drive_, freq_, damp_;
    float notch_, low_, high_, band_, peak_;
    float input_;
    float out_low_, out_high_, out_band_, out_peak_, out_notch_;
    float pre_drive_, fc_max_, sr_recip_, keep_;
};
} // namespace daisysp

#endif
