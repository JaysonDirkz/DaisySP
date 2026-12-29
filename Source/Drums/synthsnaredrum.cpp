#include "dsp.h"
#include "synthsnaredrum.h"
#include <math.h>
#include <stdlib.h>

using namespace daisysp;

void SyntheticSnareDrum::Init(float sample_rate)
{
    sample_rate_ = sample_rate;

    phase_[0]        = 0.0f;
    phase_[1]        = 0.0f;
    drum_amplitude_  = 0.0f;
    snare_amplitude_ = 0.0f;
    fm_              = 0.0f;
    hold_counter_    = 0;
    even_            = true;
    dirty_           = true;
    fm_decay_        = 1.0f - 1.0f / (0.007f * sample_rate_);
    f0_ = fm_amount_ = decay_ = snappy_ = 0.0f;

    SetSustain(false);
    SetAccent(.6f);
    SetFreq(200.f);
    SetFmAmount(.1f);
    SetDecay(.3f);
    SetSnappy(.7f);

    trig_ = false;

    drum_lp_.Init(sample_rate_);
    snare_hp_.Init(sample_rate_);
    snare_lp_.Init(sample_rate_);
}

inline float SyntheticSnareDrum::DistortedSine(float phase)
{
    float triangle = (phase < 0.5f ? phase : 1.0f - phase) * 4.0f - 1.3f;
    return 2.0f * triangle / (1.0f + fabsf(triangle));
}

void SyntheticSnareDrum::Update()
{
    dirty_ = false;

    const float decay_xt = decay_ * (1.0f + decay_ * (decay_ - 1.0f));
    drum_decay_
        = 1.0f
          - 1.0f / (0.015f * sample_rate_)
                * FastExp2(kOneTwelfth
                           * (-decay_xt * 72.0f - fm_amount_ * 12.0f
                              + snappy_ * 7.0f));
    snare_decay_
        = 1.0f
          - 1.0f / (0.01f * sample_rate_)
                * FastExp2(kOneTwelfth * (-decay_ * 60.0f - snappy_ * 7.0f));

    const float snappy = fclamp(snappy_ * 1.1f - 0.05f, 0.0f, 1.0f);
    drum_level_        = fsqrt(1.0f - snappy);
    snare_level_       = fsqrt(snappy);

    snare_hp_.SetNormalizedFreq(10.0f * f0_);
    snare_lp_.SetNormalized(35.0f * f0_, 0.5f + 2.0f * snappy);
    drum_lp_.SetNormalizedFreq(3.0f * f0_);

    float amount = fclamp((0.125f - f0_) * 8.0f, 0.0f, 1.0f);
    reset_noise_amount_ = amount * amount * fm_amount_;
}

float SyntheticSnareDrum::Process(bool trigger)
{
    if(dirty_)
        Update();

    if(trigger || trig_)
    {
        trig_            = false;
        snare_amplitude_ = drum_amplitude_ = 0.3f + 0.7f * accent_;
        fm_                                = 1.0f;
        phase_[0] = phase_[1] = 0.0f;
        hold_counter_
            = static_cast<int>((0.04f + decay_ * 0.03f) * sample_rate_);
    }

    even_ = !even_;
    if(sustain_)
    {
        snare_amplitude_ = accent_ * decay_;
        drum_amplitude_  = snare_amplitude_;
        fm_              = 0.0f;
    }
    else
    {
        // Compute all D envelopes.
        // The envelope for the drum has a very long tail.
        // The envelope for the snare has a "hold" stage which lasts between
        // 40 and 70 ms
        drum_amplitude_
            *= (drum_amplitude_ > 0.03f || even_) ? drum_decay_ : 1.0f;
        if(hold_counter_)
        {
            --hold_counter_;
        }
        else
        {
            snare_amplitude_ *= snare_decay_;
        }
        fm_ *= fm_decay_;
    }

    // The 909 circuit has a funny kind of oscillator coupling - the signal
    // leaving Q40's collector and resetting all oscillators allow some
    // intermodulation.
    float reset_noise = 0.0f;
    reset_noise += phase_[0] > 0.5f ? -1.0f : 1.0f;
    reset_noise += phase_[1] > 0.5f ? -1.0f : 1.0f;
    reset_noise *= reset_noise_amount_ * 0.025f;

    float f = f0_ * (1.0f + fm_amount_ * (4.0f * fm_));
    phase_[0] += f;
    phase_[1] += f * 1.47f;
    if(reset_noise_amount_ > 0.1f)
    {
        if(phase_[0] >= 1.0f + reset_noise)
        {
            phase_[0] = 1.0f - phase_[0];
        }
        if(phase_[1] >= 1.0f + reset_noise)
        {
            phase_[1] = 1.0f - phase_[1];
        }
    }
    else
    {
        if(phase_[0] >= 1.0f)
        {
            phase_[0] -= 1.0f;
        }
        if(phase_[1] >= 1.0f)
        {
            phase_[1] -= 1.0f;
        }
    }

    float drum = -0.1f;
    drum += DistortedSine(phase_[0]) * 0.60f;
    drum += DistortedSine(phase_[1]) * 0.25f;
    drum *= drum_amplitude_ * drum_level_;
    drum = drum_lp_.ProcessLow(drum);

    float noise = FastRand() * kRandFrac;
    float snare = snare_hp_.ProcessHigh(snare_lp_.ProcessLow(noise));
    snare       = (snare + 0.1f) * (snare_amplitude_ + fm_) * snare_level_;

    return snare + drum; // It's a snare, it's a drum, it's a snare drum.
}

void SyntheticSnareDrum::Trig()
{
    trig_ = true;
}

void SyntheticSnareDrum::SetSustain(bool sustain)
{
    sustain_ = sustain;
}

void SyntheticSnareDrum::SetAccent(float accent)
{
    accent_ = fclamp(accent, 0.f, 1.f);
}

void SyntheticSnareDrum::SetFreq(float f0)
{
    f0 /= sample_rate_;
    f0_    = fclamp(f0, 0.f, 1.f);
    dirty_ = true;
}

void SyntheticSnareDrum::SetFmAmount(float fm_amount)
{
    fm_amount  = fclamp(fm_amount, 0.f, 1.f);
    fm_amount_ = fm_amount * fm_amount;
    dirty_     = true;
}

void SyntheticSnareDrum::SetDecay(float decay)
{
    decay_ = fmax(decay, 0.f);
    dirty_ = true;
}

void SyntheticSnareDrum::SetSnappy(float snappy)
{
    snappy_ = fclamp(snappy, 0.f, 1.f);
    dirty_  = true;
}
