/*
Copyright (c) 2020 Electrosmith, Corp, Emilie Gillet

Use of this source code is governed by an MIT-style
license that can be found in the LICENSE file or at
https://opensource.org/licenses/MIT.
*/

#pragma once
#ifndef DSY_CLOCKEDNOISE_H
#define DSY_CLOCKEDNOISE_H

#include <stdint.h>
#include "Utility/dsp.h"
#ifdef __cplusplus

/** @file clockednoise.h */

namespace daisysp
{
/**  
           @brief Clocked Noise Module
       @author Ported by Ben Sergentanis 
       @date Jan 2021 
       Noise processed by a sample and hold running at a target frequency. \n \n
       Ported from pichenettes/eurorack/plaits/dsp/noise/clocked_noise.h \n
       to an independent module. \n
       Original code written by Emilie Gillet in 2016. \n
*/
class ClockedNoise
{
  public:
    ClockedNoise() {}
    ~ClockedNoise() {}

    /** Initialize module    
        \param sample_rate Audio engine sample rate
    */
    void Init(float sample_rate);

    /** Get the next floating point sample */
    inline float Process()
    {
        float       this_sample = next_sample_;
        float       next_sample = 0.0f;
        const float raw_sample  = FastRand() * (2.0f * kRandFrac) - 1.0f;

        phase_ += frequency_;
        if(phase_ >= 1.0f)
        {
            phase_ -= 1.0f;
            const float t             = phase_ / frequency_;
            const float discontinuity = raw_sample - sample_;
            this_sample += discontinuity * ThisBlepSample(t);
            next_sample = discontinuity * NextBlepSample(t);
            sample_     = raw_sample;
        }
        next_sample_ = next_sample + sample_;

        // Fades to white noise when the clock gets close to the sample rate.
        if(frequency_ <= 0.25f)
            return this_sample;
        const float raw_amount = fmin(4.0f * (frequency_ - 0.25f), 1.0f);
        return this_sample + raw_amount * (raw_sample - this_sample);
    }

    /** Set the frequency at which the next sample is generated.
        \param freq Frequency in Hz
    */
    void SetFreq(float freq);

    /** Calling this forces another random float to be generated */
    void Sync();

  private:
    // Oscillator state.
    float phase_;
    float sample_;
    float next_sample_;

    // For interpolation of parameters.
    float frequency_;

    float sample_rate_;

};
} // namespace daisysp
#endif
#endif
