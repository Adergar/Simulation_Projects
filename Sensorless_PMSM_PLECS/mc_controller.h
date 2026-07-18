#ifndef MC_CONTROLLER_H
#define MC_CONTROLLER_H

#include "stdint.h"

#define GIMBAL_2804 1
#define EXOLEM_SMALL 2
#define EXOLEM_BIG 3

#define MOTOR LEHNER6045_5



/* ===========================================================================
   Motor Parameters
   =========================================================================== */

#if MOTOR == GIMBAL_2804
   #define Ls				1.4e-3
#define Ld_est   			Ls
#define Lq_est   		    Ls
#define Rs_est 	 		    4.54
#define flux_magnet 		5.1741e-3
#define PolePairs			7.0
#define Vnom				6.9
#define Vpwm 				6.0  /* Equals the Vdc/2*/
#define Imax				0.8
#define Id_nom				0.0
#define Id_min				-Imax*0.5f
#define kv				    150.28
#define wnom				1250.0

/**
 * J = 3.5e-6/PolePairs;   % inertia kg/m2
 * b1 = 7*1.36e-6  /PolePairs;      % friction coefficient @ wr i.e b*wr
 *
 * 
 **/
#define J 		            3.5e-6


#elif MOTOR == LEHNER6045_5

#define Vdc				    62.0
#define Ls				    0.55e-6
#define Ld_est   			Ls
#define Lq_est   		    Ls
#define Rs_est 	 		    2.54e-3
#define flux_magnet 		2.5e-3
#define PolePairs			10.0
#define Vnom				Vdc/sqrtf(3.0f)   /* Equals Vdc / sqrt(3) */
#define Vpwm 				Vdc/2.0  /* Equals the Vdc/2*/
#define Imax				450
#define Id_nom				0.0
#define Id_min				-Imax/2
#define kv				    212.0
#define wnom				13613.0

/**
 * J = 3.5e-6/PolePairs;   % inertia kg/m2
 * b1 = 7*1.36e-6  /PolePairs;      % friction coefficient @ wr i.e b*wr
 */
#define J 		            0.35e-3  //inertia kg/m2
#define MOTOR_FRICTION_B	2.5e-4   //viscous part 

#endif


typedef struct
{
    /* Current Controller*/
    float Va_conv, Vb_conv;
	float Vd_conv, Vq_conv;
	float Vaconv_sat, Vbconv_sat;
	float Vd_ref, Vq_ref;
	float Vsat;
    float Ia,Ib,Ic;
    float dutyA, dutyB, dutyC;

	float ed, ed_p, ed_i, ed_last;
	float eq, eq_p, eq_i, eq_last;
	float Kp, Ki, Ra;
	float ia, ib;
	float id, iq, id_ref, iq_ref;
	float Cd, Cq;
	float Edest,Eqest;
	float lamda, al;

	float Ts;

	float sin,cos;
	float sin_pwm,cos_pwm;
    
    /* PLL Estimator */
    float wr;
	float w1_est;
	float angle;
	float angle_pwm;
	float wbase;
	float flux;

    /* SPEED Controller + Field Weakening */
	float ba;
	float kfw, afw;
	float idref_sat, iqref_sat;
	float speed_ref;
	float speed_est;
	float s_error, s_err_i;
	float Kp_s, Ki_s;
	
	float wm , thetam;

	/**
	 * flux_magnet_est is constant in PMSM, so ba,Kp_SC,Ki_SC is constant.
	 * ba = (2/3)*(asJ - b1)/PolePairs/flux_magnet_est;
	 * Kp_SC = (2/3)*asJ/PolePairs/flux_magnet_est;
	 * Ki_SC = (2/3)*as2J/PolePairs/flux_magnet_est;
	 *
	 */

} mc_CTRL_Handle_t;

void mc_CalculateGains(mc_CTRL_Handle_t *mc, float trc,float trs,float tfw);
void mc_InitController(mc_CTRL_Handle_t *mc, float Ts);

/**  
 * @brief  Motor Current Controller
 * @param  Controller_Mode: 0 - only current control, 1 - speed and current control
 * @brief  Returns: Va_conv, Vb_conv (Voltage references for the converter
 * @brief  Field weakening is included in the current controller
 */
void mc_MotorController(mc_CTRL_Handle_t *mc, uint8_t Controller_Mode);

/**
 * @brief Speed Controller to be called at a slower rate than the current controller
 * @param mc: Pointer to the motor controller handle
 * @brief Updates the iq_ref based on the speed error and includes anti-windup for the integral term
 * @details trs is the speed controller time constant this is set in the mc_CalculateGains function and affects the responsiveness of the speed controller. A smaller trs results in a more aggressive speed response, while a larger trs provides a smoother but slower response. The speed controller should be called at a slower rate than the current controller to allow for proper convergence of the speed error and to prevent excessive computational load.
 * @note The speed controller should be called at a slower rate than the current controller (to allow for proper convergence of the speed error?) and to prevent excessive computational load.
 * @note The speed controller includes anti-windup for the integral term to prevent excessive accumulation.
 */
void mc_SpeedController(mc_CTRL_Handle_t *mc);

void PWM(float Valpha, float Vbeta, float *Valpha_ref, float *Vbeta_ref, float Vbase);

#endif // MC_CONTROLLER_H