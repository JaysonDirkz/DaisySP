#include "dsp.h"
#include "analogsnaredrum.h"
#include <math.h>
#include <stdlib.h>

using namespace daisysp;

void AnalogSnareDrum::Init(float sample_rate)
{
    sample_rate_ = sample_rate;

    trig_ = false;

    pulse_remaining_samples_ = 0;
    pulse_                   = 0.0f;
    pulse_height_            = 0.0f;
    pulse_lp_                = 0.0f;
    noise_envelope_          = 0.0f;
    pulse_decay_             = 1.0f - 1.0f / (0.1e-3f * sample_rate_);

    accent_ = f0_ = tone_ = decay_ = snappy_ = 0.0f;
    SetSustain(false);
    SetAccent(.6f);
    SetFreq(200.f);
    SetDecay(.3f);
    SetSnappy(.7f);
    SetTone(.5f);
    dirty_ = true;

    for(int i = 0; i < kNumModes; ++i)
    {
        low_[i] = band_[i] = 0.f;
        phase_[i]          = 0.f;
    }
    noise_filter_.Init(sample_rate_);
}

/** Trigger the drum */
void AnalogSnareDrum::Trig()
{
    trig_ = true;
}

void AnalogSnareDrum::SetSustain(bool sustain)
{
    sustain_ = sustain;
}

void AnalogSnareDrum::SetAccent(float accent)
{
    accent_ = fclamp(accent, 0.f, 1.f);
}

void AnalogSnareDrum::SetFreq(float f0)
{
    f0_    = fclamp(f0 / sample_rate_, 0.f, .4f);
    dirty_ = true;
}

void AnalogSnareDrum::SetTone(float tone)
{
    tone_  = 2.f * fclamp(tone, 0.f, 1.f);
    dirty_ = true;
}

void AnalogSnareDrum::SetDecay(float decay)
{
    decay_ = decay;
    dirty_ = true;
}

void AnalogSnareDrum::SetSnappy(float snappy)
{
    snappy_ = fclamp(snappy, 0.f, 1.f);
    dirty_  = true;
}

void AnalogSnareDrum::Update()
{
    static const float kModeFrequencies[kNumModes]
        = {1.00f, 2.00f, 3.18f, 4.16f, 5.62f};
    static constexpr float kDrive = 0.5f;

    dirty_ = false;

    const float decay_xt = decay_ * (1.0f + decay_ * (decay_ - 1.0f));
    const float q        = 2000.0f * FastExp2(decay_xt * 7.0f);
    noise_envelope_decay_
        = 1.0f
          - 0.0017f
                * FastExp2(kOneTwelfth * (-decay_ * (50.0f + snappy_ * 10.0f)));
    exciter_leak_ = snappy_ * (2.0f - snappy_) * 0.1f;

    const float snappy = fclamp(snappy_ * 1.1f - 0.05f, 0.0f, 1.0f);
    noise_gain_        = snappy * 2.0f;
    shell_gain_        = 1.0f - snappy;

    for(int i = 0; i < kNumModes; ++i)
    {
        const float f   = fmin(f0_ * kModeFrequencies[i], 0.499f);
        const float res = fmin(f * (i == 0 ? q * 0.2f : q * 0.05f), 1.0f);
        f_[i]           = f;
        coef_[i]        = Svf::Coefficient(f);
        keep_[i]  = Svf::Keep(coef_[i], Svf::Damping(coef_[i], res));
        drive_[i]       = kDrive * res;
    }

    float tone = tone_;
    if(tone < 0.666667f)
    {
        // 808-style (2 modes)
        tone *= 1.5f;
        gain_[0] = 1.5f + (1.0f - tone) * (1.0f - tone) * 4.5f;
        gain_[1] = 2.0f * tone + 0.15f;
        gain_[2] = gain_[3] = gain_[4] = 0.f;
    }
    else
    {
        // What the 808 could have been if there were extra modes!
        tone     = (tone - 0.666667f) * 3.0f;
        gain_[0] = 1.5f - tone * 0.5f;
        gain_[1] = 2.15f - tone * 0.7f;
        gain_[2] = tone;
        gain_[3] = tone * tone;
        gain_[4] = gain_[3] * gain_[3];
    }

    const float f_noise = f0_ * 16.0f;
    noise_filter_.SetNormalized(f_noise, f_noise * 1.5f);
}

float AnalogSnareDrum::Process(bool trigger)
{
    if(dirty_)
        Update();

    if(trigger || trig_)
    {
        trig_                    = false;
        pulse_remaining_samples_ = static_cast<int>(1.0e-3f * sample_rate_);
        pulse_height_            = 3.0f + 7.0f * accent_;
        noise_envelope_          = 2.0f;
    }

    // Q45 / Q46
    if(pulse_remaining_samples_)
    {
        --pulse_remaining_samples_;
        pulse_ = pulse_remaining_samples_ ? pulse_height_ : pulse_height_ - 1.0f;
    }
    else
    {
        pulse_ *= pulse_decay_;
    }
    const float pulse = pulse_;

    // R189 / C57 / R190 + C58 / C59 / R197 / R196 / IC14
    pulse_lp_ = fclamp(pulse_lp_, pulse, 0.75f);

    const float excitation_0 = (pulse - pulse_lp_) + 0.006f * pulse;
    const float excitation_n = 0.026f * pulse;

    // The resonators keep running in sustain mode, as the sound may switch back.
    float low[kNumModes], band[kNumModes], sum[kNumModes];
#pragma GCC unroll 5
    for(int i = 0; i < kNumModes; ++i)
    {
        low[i]  = low_[i];
        band[i] = band_[i];
    }
#pragma GCC unroll 5
    for(int i = 0; i < kNumModes; ++i)
    {
        Svf::Pass(i ? excitation_n : excitation_0,
                  coef_[i],
                  keep_[i],
                  drive_[i],
                  low[i],
                  band[i]);
        sum[i] = band[i];
    }
#pragma GCC unroll 5
    for(int i = 0; i < kNumModes; ++i)
    {
        Svf::Pass(i ? excitation_n : excitation_0,
                  coef_[i],
                  keep_[i],
                  drive_[i],
                  low[i],
                  band[i]);
        sum[i] = 0.5f * (sum[i] + band[i]);
    }
#pragma GCC unroll 5
    for(int i = 0; i < kNumModes; ++i)
    {
        low_[i]  = low[i];
        band_[i] = band[i];
    }

    float       shell   = 0.0f;
    const float sustain = accent_ * decay_;
    if(sustain_)
    {
        for(int i = 0; i < kNumModes; ++i)
        {
            phase_[i] += f_[i];
            if(phase_[i] >= 1.f)
                phase_[i] -= 1.f;
            shell += gain_[i] * FastSinTurns(phase_[i]);
        }
        shell *= sustain * 0.25f;
    }
    else
    {
        shell = gain_[0] * (sum[0] + excitation_0 * exciter_leak_);
        const float leak = excitation_n * exciter_leak_;
#pragma GCC unroll 5
        for(int i = 1; i < kNumModes; ++i)
            shell += gain_[i] * (sum[i] + leak);
    }
    shell = SoftClip(shell);

    // C56 / R194 / Q48 / C54 / R188 / D54
    noise_envelope_ *= noise_envelope_decay_;
    float noise = fmax(2.0f * FastRand() * kRandFrac - 1.0f, 0.0f);
    noise *= (sustain_ ? sustain : noise_envelope_) * noise_gain_;

    // C66 / R201 / C67 / R202 / R203 / Q49
    // IC13
    return noise_filter_.ProcessBand(noise) + shell * shell_gain_;
}
