#include "resonator.h"
#include <math.h>

using namespace daisysp;

void Resonator::Init(float position, int resolution, float sample_rate)
{
    sample_rate_ = sample_rate;
    dirty_       = true;
    frequency_ = structure_ = brightness_ = damping_ = 0.f;

    SetFreq(440.f);
    SetStructure(.5f);
    SetBrightness(.5f);
    SetDamping(.5f);

    resolution_ = fmin(resolution, kMaxNumModes);

    for(int i = 0; i < resolution; ++i)
    {
        mode_amplitude_[i] = cosf(position * TWOPI_F) * 0.25f;
    }

    for(int i = 0; i < kMaxNumModes; ++i)
    {
        state_1_[i] = state_2_[i] = 0.0f;
    }
    active_ = 0;
    dirty_  = true;
}

inline float NthHarmonicCompensation(int n, float stiffness)
{
    float stretch_factor = 1.0f;
    for(int i = 0; i < n - 1; ++i)
    {
        stretch_factor += stiffness;
        if(stiffness < 0.0f)
        {
            stiffness *= 0.93f;
        }
        else
        {
            stiffness *= 0.98f;
        }
    }
    return 1.0f / stretch_factor;
}

void Resonator::Update()
{
    dirty_ = false;

    //convert Hz to cycles / sample
    float stiffness  = CalcStiff(structure_);
    float f0         = frequency_ * NthHarmonicCompensation(3, stiffness);
    float brightness = brightness_;

    float harmonic       = f0;
    float stretch_factor = 1.0f;

    // 500 * 2^(damping * 79.7 / 12), squared
    float q = 500.0f * FastExp2(damping_ * (79.7f * 2.0f * ratiofrac_));
    brightness *= 1.0f - structure_ * 0.3f;
    brightness *= 1.0f - damping_ * 0.3f;
    float q_loss = brightness * (2.0f - brightness) * 0.85f + 0.15f;

    static constexpr float kTanA = 3.260e-01f * PI_F * PI_F * PI_F;
    static constexpr float kTanB = 1.823e-01f * PI_F * PI_F * PI_F * PI_F * PI_F;

    int active = 0;
    for(int i = 0; i < resolution_; i += kModeBatchSize)
    {
        float g[kModeBatchSize], gq[kModeBatchSize], den[kModeBatchSize];
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
        {
            float f = harmonic * stretch_factor;
            if(f < 0.499f)
                active = i + k + 1;
            else
                f = 0.499f;
            out_gain_[i + k] = mode_amplitude_[i + k] * (1.0f - f * 2.0f);

            const float mode_q = 1.0f + f * q;
            const float f2     = f * f;
            g[k]               = f * (PI_F + f2 * (kTanA + kTanB * f2));
            gq[k]              = g[k] * mode_q;
            den[k]             = mode_q + g[k] * (1.0f + gq[k]);

            stretch_factor += stiffness;
            // Negative: make sure that the partials do not fold back into negative
            // frequencies. Positive: this helps adding a few extra partials in the
            // highest frequencies.
            stiffness *= stiffness < 0.0f ? 0.93f : 0.98f;
            harmonic += f0;
            q *= q_loss;
        }

        // Four reciprocals with one division.
        const float d01 = den[0] * den[1], d23 = den[2] * den[3];
        const float r   = 1.0f / (d01 * d23);
        const float r01 = r * d23, r23 = r * d01;
        const float inv[kModeBatchSize]
            = {r01 * den[1], r01 * den[0], r23 * den[3], r23 * den[2]};
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
        {
            in_gain_[i + k] = gq[k] * inv[k];
            loss_[i + k]    = g[k] * (1.0f + gq[k]) * inv[k];
            feed_[i + k]    = 2.0f * g[k];
        }
    }

    active = (active + kModeBatchSize - 1) & ~(kModeBatchSize - 1);
    for(int i = active; i < active_; ++i)
    {
        state_1_[i] = state_2_[i] = 0.0f;
    }
    active_ = active;
}

float Resonator::Process(const float in)
{
    if(dirty_)
        Update();

    float out = 0.f;
    for(int i = 0; i < active_; i += kModeBatchSize)
    {
        float s1[kModeBatchSize], s2[kModeBatchSize], bp[kModeBatchSize];
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
        {
            s1[k] = state_1_[i + k];
            s2[k] = state_2_[i + k];
        }
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
            bp[k] = s1[k] + in_gain_[i + k] * (in - s2[k]);
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
            bp[k] -= loss_[i + k] * s1[k];
#pragma GCC unroll 4
        for(int k = 0; k < kModeBatchSize; ++k)
        {
            state_1_[i + k] = bp[k] + (bp[k] - s1[k]);
            state_2_[i + k] = s2[k] + feed_[i + k] * bp[k];
            out += out_gain_[i + k] * bp[k];
        }
    }
    return out;
}

void Resonator::SetFreq(float freq)
{
    freq /= sample_rate_;
    dirty_ |= freq != frequency_;
    frequency_ = freq;
}

void Resonator::SetStructure(float structure)
{
    structure = fmax(fmin(structure, 1.f), 0.f);
    dirty_ |= structure != structure_;
    structure_ = structure;
}

void Resonator::SetBrightness(float brightness)
{
    brightness = fmax(fmin(brightness, 1.f), 0.f);
    dirty_ |= brightness != brightness_;
    brightness_ = brightness;
}

void Resonator::SetDamping(float damping)
{
    damping = fmax(fmin(damping, 1.f), 0.f);
    dirty_ |= damping != damping_;
    damping_ = damping;
}

float Resonator::CalcStiff(float sig)
{
    if(sig < .25f)
    {
        sig = .25f - sig;
        sig = -sig * .25f;
    }
    else if(sig < .3f)
    {
        sig = 0.f;
    }
    else if(sig < .9f)
    {
        sig -= .3f;
        sig *= stiff_frac_2;
    }
    else
    {
        sig -= .9f;
        sig *= 10; // div by .1
        sig *= sig;
        sig = 1.5f - FastCosTurns(sig * .5f) * .5f;
    }
    return sig;
}
