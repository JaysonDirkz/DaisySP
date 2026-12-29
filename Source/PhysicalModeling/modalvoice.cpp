#include "modalvoice.h"
#include <algorithm>

using namespace daisysp;

void ModalVoice::Init(float sample_rate)
{
    sample_rate_ = sample_rate;
    aux_         = 0.f;

    state_1_ = state_2_ = 0.f;
    trig_               = false;
    dirty_              = true;
    resonator_.Init(0.015f, 24, sample_rate_);
    dust_.Init();

    SetSustain(false);
    SetFreq(440.f);
    SetAccent(.3f);
    SetStructure(.6f);
    SetBrightness(.8f);
    SetDamping(.6f);
}

void ModalVoice::SetSustain(bool sustain)
{
    dirty_ |= sustain != sustain_;
    sustain_ = sustain;
}

void ModalVoice::Trig()
{
    trig_ = true;
}

void ModalVoice::SetFreq(float freq)
{
    resonator_.SetFreq(freq);
    f0_ = freq / sample_rate_;
    f0_ = fclamp(f0_, 0.f, .25f);
    dirty_ = true;
}

void ModalVoice::SetAccent(float accent)
{
    accent_ = fclamp(accent, 0.f, 1.f);
    dirty_  = true;
}

void ModalVoice::SetStructure(float structure)
{
    resonator_.SetStructure(structure);
}

void ModalVoice::SetBrightness(float brightness)
{
    brightness_ = fclamp(brightness, 0.f, 1.f);
    density_    = brightness_ * brightness_;
    dirty_      = true;
}

void ModalVoice::SetDamping(float damping)
{
    damping_ = fclamp(damping, 0.f, 1.f);
    dirty_   = true;
}

float ModalVoice::GetAux()
{
    return aux_;
}

void ModalVoice::Update()
{
    dirty_ = false;

    const float brightness
        = brightness_ + 0.25f * accent_ * (1.0f - brightness_);
    const float damping = damping_ + 0.25f * accent_ * (1.0f - damping_);
    attenuation_        = 1.0f - damping * 0.5f;

    const float range = sustain_ ? 36.0f : 60.0f;
    const float f     = sustain_ ? 4.0f * f0_ : 2.0f * f0_;
    cutoff_           = fclamp(
        f
            * FastExp2(kOneTwelfth
                       * ((brightness * (2.0f - brightness) - 0.5f) * range)),
        1.0e-6f,
        0.499f);
    const float r = sustain_ ? 1.0f / 0.7f : 1.0f / 1.5f;

    static constexpr float kPiPow3 = PI_F * PI_F * PI_F;
    static constexpr float kPiPow5 = kPiPow3 * PI_F * PI_F;
    const float            f2      = cutoff_ * cutoff_;
    g_ = cutoff_ * (PI_F + f2 * (3.260e-01f * kPiPow3 + 1.823e-01f * kPiPow5 * f2));
    r_plus_g_ = r + g_;
    h_        = 1.0f / (1.0f + g_ * r_plus_g_);

    const float dust_f = 0.00005f + 0.99995f * density_ * density_;
    dust_.SetDensity(dust_f);
    dust_gain_ = (4.0f - dust_f * 3.0f) * accent_;

    resonator_.SetBrightness(brightness);
    resonator_.SetDamping(damping);
}

float ModalVoice::Process(bool trigger)
{
    if(dirty_)
        Update();

    float temp = 0.f;
    // Synthesize excitation signal.
    if(sustain_)
    {
        temp = dust_.Process() * dust_gain_;
    }
    else if(trigger || trig_)
    {
        const float amplitude = (0.12f + 0.08f * accent_) * attenuation_;
        temp  = amplitude * FastExp2(cutoff_ * cutoff_ * 2.0f) / cutoff_;
        trig_ = false;
    }

    const float hp = (temp - r_plus_g_ * state_1_ - state_2_) * h_;
    const float bp = g_ * hp + state_1_;
    state_1_       = g_ * hp + bp;
    const float lp = g_ * bp + state_2_;
    state_2_       = g_ * bp + lp;

    aux_ = lp;

    return resonator_.Process(lp);
}
