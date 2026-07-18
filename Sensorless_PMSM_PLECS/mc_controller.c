#include "mc_controller.h"
#include "math.h"
#include "stdint.h"
#include <stdio.h>


#ifndef Mode
#define Mode 
#endif



#define Sensorless_Mode 1
#define Sensored_Mode 2
#define Mode Sensorless_Mode 
#define REDUCED_CLARKE 1
#define FULL_CLARKE 2
#define CLARKE  FULL_CLARKE



#define MAX_Ktracking 0.001


/* Helper Macros */
#ifndef PI
#define PI 3.14159265358979f
#endif

#define abs(x) (x >= 0.0f ? x : -x)
#define sign(x) (x >= 0.0f ? 1.0f : -1.0f)
#define min(a, b) (a < b ? a : b)
#define max(a, b) (a > b ? a : b)
#define sat(a, b) (fminf(fabsf(a), b)) * sign(a)
#define clamp(in, high, low) (fminf(fmaxf(in, low), high))

void mc_CalculateGains(mc_CTRL_Handle_t *mc, float trc, float trs, float tfw)
{
    float wsampling = 2.0f * PI / mc->Ts;
    float ac, as, afw;
    float asJ, as2J;
    /* Current Controller Gains */
    ac = 2.2f / (trc);
    mc->Kp = ac * Ls;
    mc->Ki = ac * ac * Ls;
    mc->Ra = ac * Ls - Rs_est;

    /* Speed controller gains*/
    as = 2.2f / (trs);
  
    as2J = as*as*J; 
    asJ = as*J ;
    mc->Kp_s =  (2.0f/3.0f)*asJ/ PolePairs / PolePairs / flux_magnet;
    mc->Ki_s = (2.0f/3.0f) *as2J / PolePairs / PolePairs / flux_magnet;
    mc->ba = (2.0f/3.0f)*(asJ-MOTOR_FRICTION_B)/ PolePairs / PolePairs / flux_magnet;

    /* PLL filter gain */
    mc->al = 60.0f * as;

    /* Field weakening gains*/
    mc->afw = 2.2f / (tfw);
    
}

void mc_InitController(mc_CTRL_Handle_t *mc, float Ts)
{
    *mc = (mc_CTRL_Handle_t){0};

    mc->Ts = Ts;

    /* Initialize other parameters */
    mc->flux = flux_magnet;
    mc->wbase = wnom;
}

/**
 * @brief  Motor Current Controller
 * @param  Controller_Mode: 0 - only current control, 1 - speed and current control
 * @brief  Returns: Va_conv, Vb_conv (Voltage references for the converter
 * @brief  Field weakening is included in the current controller
 */


uint8_t delay = 0;
uint8_t lgn = 5;  // Speed controller is called every 2 current controller calls, adjust as needed for the desired speed control frequency

void mc_MotorController(mc_CTRL_Handle_t *mc, uint8_t Controller_Mode)
{
    delay++;
    if(delay>=lgn)
    {
     
     delay = 0;
     /* Field Weakening controller */
    mc->kfw = (mc->afw) / 2.0f / Ld_est / Vnom / fmaxf((mc->w1_est), mc->wbase);
    float V_target_sq = 0.98*(Vnom *Vnom);
    float V_current_sq = (mc->Vd_ref * mc->Vd_ref) + (mc->Vq_ref * mc->Vq_ref);
    mc->id_ref += (lgn*mc->Ts * mc->kfw * (V_target_sq - V_current_sq));
    mc->id_ref= fminf(fmaxf(mc->id_ref, Id_min), Id_nom);
    mc->idref_sat=mc->id_ref;


    mc_SpeedController(mc);

    }

#if (Mode == Sensorless_Mode)
     /* Flux Estimation*/
    mc->lamda = 2.4142f*sign(mc->w1_est);

    mc->Edest = mc->lamda * (mc->Vd_conv - Rs_est * mc->id_ref + Lq_est * mc->w1_est * mc->iq_ref);
    mc->Eqest = mc->Vq_conv - Rs_est * mc->iq_ref - Ld_est * mc->w1_est * mc->id_ref;
    mc->w1_est = mc->w1_est +  mc->Ts * mc->al * (((1.0f / mc->flux) * (mc->Eqest - mc->Edest)) - mc->w1_est);
    mc->angle = fmodf((mc->angle + mc->w1_est * mc->Ts), 2.0f * PI);

    #elif (Mode == Sensored_Mode)
    mc->angle = fmodf((mc->angle + w_mech  * mc->Ts), 2.0f * PI);
#endif


    mc->sin = sinf(mc->angle);
    mc->cos = cosf(mc->angle);


    /* Clarke Algorithm */
#if CLARKE==REDUCED_CLARKE
    mc->ia = mc->Ia;
    mc->ib = (1.0f/sqrtf(3.0f)) * (mc->Ia + 2.0f * mc->Ib);
#elif CLARKE==FULL_CLARKE
    mc->ia = (2.0f/3.0f) * mc->Ia - (1.0f/3.0f) * mc->Ib - (1.0f/3.0f) * mc->Ic;
    mc->ib = (mc->Ib - mc->Ic) * (1.0f/sqrtf(3.0f));
#endif

    /* Park Transformation*/
    mc->id = mc->cos * mc->ia + mc->sin * mc->ib;
    mc->iq = -mc->sin * mc->ia + mc->cos * mc->ib;

    /* Current Errors*/
    mc->ed = mc->idref_sat - mc->id;
    mc->eq = mc->iqref_sat - mc->iq;

    /* PI Current Controller*/
    mc->ed_p = mc->Kp * mc->ed;
    mc->eq_p = mc->Kp * mc->eq;


    mc->Cd = (mc->id * mc->Ra + Lq_est * mc->w1_est * mc->iq);
    mc->Cq = (mc->iq * mc->Ra - Ld_est * mc->w1_est * mc->id);

    mc->Vd_ref = mc->ed_p + mc->Ki *mc->ed_i - mc->Cd ;
    mc->Vq_ref = mc->eq_p + mc->Ki *mc->eq_i - mc->Cq ;
  
    /* Voltage Inverse Parke*/
    mc->angle_pwm = fmodf(mc->angle + mc->w1_est * 1.50f * mc->Ts, 2.0f * PI); // Feedforward angle compensation for delay of 1.5 Ts in the voltage application
    mc->sin_pwm = sinf(mc->angle_pwm);
    mc->cos_pwm = cosf(mc->angle_pwm);

    mc->Va_conv = mc->Vd_ref * mc->cos_pwm - mc->Vq_ref * mc->sin_pwm;
    mc->Vb_conv = mc->Vd_ref * mc->sin_pwm + mc->Vq_ref * mc->cos_pwm;

     /* Voltage saturation*/
    // mc->Vaconv_sat  = sat(mc->Va_conv, Vnom);
    // mc->Vbconv_sat = sat(mc->Vb_conv, Vnom);
    PWM(mc->Va_conv, mc->Vb_conv, &mc->Vaconv_sat, &mc->Vbconv_sat, Vnom);

    // // /* Clarke for the Vdref_sat and Vqref_sat*/
    mc->Vd_conv = mc->Vaconv_sat * mc->cos_pwm + mc->Vbconv_sat * mc->sin_pwm;
    mc->Vq_conv = -mc->Vaconv_sat * mc->sin_pwm + mc->Vbconv_sat * mc->cos_pwm;
    
    /* Update Integral terms with Anti Windup*/
    mc->ed_i +=   mc->Ts * (mc->ed + (1.0f/mc->Kp) * (mc->Vd_conv- mc->Vd_ref ));
    mc->eq_i +=   mc->Ts * (mc->eq + (1.0f/mc->Kp) * (mc->Vq_conv - mc->Vq_ref));

}


void mc_SpeedController(mc_CTRL_Handle_t *mc)
{
    /* Speed Controller */
    mc->s_error = mc->speed_ref - mc->w1_est;
    // 1. Calculate Torque command based on speed selection
    mc->iq_ref =  mc->s_error* mc->Kp_s + mc->Ki_s * mc->s_err_i - mc->ba * mc->w1_est;
    mc->iqref_sat = sat(mc->iq_ref, sqrtf((Imax * Imax) - (mc->idref_sat * mc->idref_sat)));
    mc->s_err_i += lgn*mc->Ts * (mc->s_error +(1.0f / mc->Kp_s) * (mc->iqref_sat - mc->iq_ref));

}

void PWM(float Valpha, float Vbeta, float *Valpha_ref, float *Vbeta_ref, float Vbase)
{
    if (Valpha_ref == NULL || Vbeta_ref == NULL || Vbase == 0.0f)
    {
        return;
    }

    const float inv_sqrt3 = 0.5773502691896258f;
    const float two_over_sqrt3 = 1.1547005383792515f;
    const float half_over_sqrt3 = 0.2886751345948129f;

    float s_a = (two_over_sqrt3 * Valpha) / Vbase;
    float s_b = (-inv_sqrt3 * Valpha + Vbeta) / Vbase;
    float s_c = (-inv_sqrt3 * Valpha - Vbeta) / Vbase;

    float s_max = fmaxf(s_a, fmaxf(s_b, s_c));
    float s_min = fminf(s_a, fminf(s_b, s_c));
    float s_offset = (s_max + s_min) * 0.5f;

    s_a -= s_offset;
    s_b -= s_offset;
    s_c -= s_offset;

    s_max = fmaxf(s_a, fmaxf(s_b, s_c));
    float scale = fmaxf(1.0f, s_max);

    s_a /= scale;
    s_b /= scale;
    s_c /= scale;

    *Valpha_ref = Vbase * (inv_sqrt3 * s_a - half_over_sqrt3 * s_b - half_over_sqrt3 * s_c);
    *Vbeta_ref = Vbase * (0.5f * s_b - 0.5f * s_c);
}