/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2024 Thomas Sandnes (thomas.d.sandnes@durham.ac.uk)
 *               2024 Jacob Kegerreis (jacob.kegerreis@durham.ac.uk)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/

#ifndef SWIFT_REMIX_HYDRO_KERNELS_H
#define SWIFT_REMIX_HYDRO_KERNELS_H

/**
 * @file REMIX/hydro_kernels.h
 * @brief Utilities for REMIX hydro kernels.
 */

#include "const.h"
#include "dimension.h"
#include "hydro_parameters.h"
#include "math.h"

/**
 * @brief Prepares extra kernel parameters for a particle for the density
 * calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void hydro_init_part_extra_kernel(
    struct part *restrict p) {

  p->m0 = 0.f;

  p->grad_m0[0] = 0.f;
  p->grad_m0[1] = 0.f;
  p->grad_m0[2] = 0.f;
}

/**
 * @brief Extra kernel density interaction between two particles
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_density_extra_kernel(struct part *restrict pi,
                                       struct part *restrict pj,
                                       const float dx[3], const float wi,
                                       const float wj, const float wi_dx,
                                       const float wj_dx) {

  /* Get r and 1/r. */
  const float r = sqrtf(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
  const float r_inv = r ? 1.0f / r : 0.0f;
  const float volume_i = pi->mass / pi->rho_evol;
  const float volume_j = pj->mass / pj->rho_evol;

  /* Geometric moments and gradients that use an unmodified kernel (Sandnes+2025
   * Eqn. 50 and its gradient). Used in the normalising term (Eqn. 51) and in
   * gradient estimates (using Eqn. 30) that are used for the calculation of
   * grad-h terms (Eqn. 31) and in the artificial viscosity (Eqn. 35) and
   * diffusion (Eqns. 46 and 47) schemes */
  pi->m0 += wi * volume_j;
  pj->m0 += wj * volume_i;

  pi->grad_m0[0] += dx[0] * wi_dx * r_inv * volume_j;
  pi->grad_m0[1] += dx[1] * wi_dx * r_inv * volume_j;
  pi->grad_m0[2] += dx[2] * wi_dx * r_inv * volume_j;

  pj->grad_m0[0] += -dx[0] * wj_dx * r_inv * volume_i;
  pj->grad_m0[1] += -dx[1] * wj_dx * r_inv * volume_i;
  pj->grad_m0[2] += -dx[2] * wj_dx * r_inv * volume_i;
}

/**
 * @brief Extra kernel density interaction between two particles (non-symmetric)
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_nonsym_density_extra_kernel(struct part *restrict pi,
                                              const struct part *restrict pj,
                                              const float dx[3], const float wi,
                                              const float wi_dx) {

  /* Get r and 1/r. */
  const float r = sqrtf(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
  const float r_inv = r ? 1.0f / r : 0.0f;
  const float volume_j = pj->mass / pj->rho_evol;

  /* Geometric moments and gradients that use an unmodified kernel (Sandnes+2025
   * Eqn. 50 and its gradient). Used in the normalising term (Eqn. 51) and in
   * gradient estimates (using Eqn. 30) that are used for the calculation of
   * grad-h terms (Eqn. 31) and in the artificial viscosity (Eqn. 35) and
   * diffusion (Eqns. 46 and 47) schemes */
  pi->m0 += wi * volume_j;

  pi->grad_m0[0] += dx[0] * wi_dx * r_inv * volume_j;
  pi->grad_m0[1] += dx[1] * wi_dx * r_inv * volume_j;
  pi->grad_m0[2] += dx[2] * wi_dx * r_inv * volume_j;
}

/**
 * @brief Finishes extra kernel parts of the density calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_end_density_extra_kernel(struct part *restrict p) {

  const float h = p->h;
  const float h_inv = 1.0f / h;                       /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv);       /* 1/h^d */
  const float h_inv_dim_plus_one = h_inv_dim * h_inv; /* 1/h^(d+1) */

  /* Geometric moments and gradients that use an unmodified kernel (Sandnes+2025
   * Eqn. 50 and its gradient). Used in the normalising term (Eqn. 51) and in
   * gradient estimates (using Eqn. 30) that are used for the calculation of
   * grad-h terms (Eqn. 31) and in the artificial viscosity (Eqn. 35) and
   * diffusion (Eqns. 46 and 47) schemes */
  p->m0 += p->mass * kernel_root / p->rho_evol;
  p->m0 *= h_inv_dim;
  p->grad_m0[0] *= h_inv_dim_plus_one;
  p->grad_m0[1] *= h_inv_dim_plus_one;
  p->grad_m0[2] *= h_inv_dim_plus_one;
}

/**
 * @brief Prepares extra kernel parameters for a particle for the gradient
 * calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_prepare_gradient_extra_kernel(struct part *restrict p) {

  /* Initialise geometric moment matrices (ij-mean, for linear-order repr.
   * kernel) */
  zero_sym_matrix(&p->gradient.m2_bar);
  zero_sym_matrix(&p->gradient.grad_m2_bar[0]);
  zero_sym_matrix(&p->gradient.grad_m2_bar[1]);
  zero_sym_matrix(&p->gradient.grad_m2_bar[2]);
  zero_sym_matrix(&p->gradient.grad_m2_bar_gradhterm);
  zero_sym_matrix(&p->L);

  /* Geometric moments and gradients that us a kernel given by 0.5 * (W_{ij} +
   * W_{ji}). These are used to construct the linear-order repr. kernel */
  p->gradient.m0_bar = 0.f;
  p->gradient.grad_m0_bar_gradhterm = 0.f;
  memset(p->gradient.m1_bar, 0.f, 3 * sizeof(float));
  memset(p->gradient.grad_m0_bar, 0.f, 3 * sizeof(float));
  memset(p->gradient.grad_m1_bar_gradhterm, 0.f, 3 * sizeof(float));
  memset(p->gradient.grad_m1_bar, 0.f, 3 * 3 * sizeof(float));
}

/**
 * @brief Extra kernel gradient interaction between two particles
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_gradient_extra_kernel(struct part *restrict pi,
                                        struct part *restrict pj,
                                        const float dx[3], const float wi,
                                        const float wj, const float wi_dx,
                                        const float wj_dx) {

  /* Get r and 1/r. */
  const float r = sqrtf(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
  const float r_inv = r ? 1.0f / r : 0.0f;

  const float hi = pi->h;
  const float hi_inv = 1.0f / hi;                        /* 1/h */
  const float hi_inv_dim = pow_dimension(hi_inv);        /* 1/h^d */
  const float hi_inv_dim_plus_one = hi_inv_dim * hi_inv; /* 1/h^(d+1) */

  const float hj = pj->h;
  const float hj_inv = 1.0f / hj;                        /* 1/h */
  const float hj_inv_dim = pow_dimension(hj_inv);        /* 1/h^d */
  const float hj_inv_dim_plus_one = hj_inv_dim * hj_inv; /* 1/h^(d+1) */

  /* Volume elements */
  const float volume_i = pi->mass / pi->rho_evol;
  const float volume_j = pj->mass / pj->rho_evol;

  /* Mean ij kernels and gradients */
  const float wi_term = 0.5f * (wi * hi_inv_dim + wj * hj_inv_dim);
  const float wj_term = wi_term;
  float wi_dx_term[3], wj_dx_term[3];
  const float mean_dw_dr =
      0.5f * (wi_dx * hi_inv_dim_plus_one + wj_dx * hj_inv_dim_plus_one);
  wi_dx_term[0] = dx[0] * r_inv * mean_dw_dr;
  wi_dx_term[1] = dx[1] * r_inv * mean_dw_dr;
  wi_dx_term[2] = dx[2] * r_inv * mean_dw_dr;
  wj_dx_term[0] = -wi_dx_term[0];
  wj_dx_term[1] = -wi_dx_term[1];
  wj_dx_term[2] = -wi_dx_term[2];

  /* Grad-h term, dW/dh */
  const float wi_dx_gradhterm = -0.5f *
                                (hydro_dimension * wi + (r * hi_inv) * wi_dx) *
                                hi_inv_dim_plus_one;
  const float wj_dx_gradhterm = -0.5f *
                                (hydro_dimension * wj + (r * hj_inv) * wj_dx) *
                                hj_inv_dim_plus_one;

  /* Geometric moments m_0, m_1, and m_2 (Sandnes+2025 Eqns. 24--26), their
   * gradients (Sandnes+2025 Eqns. B.10--B.12, initially we only construct the
   * first terms in Eqns. B.11 and B.12) and grad-h terms (from second term
   * in Eqn. 29 when used in Eqns. B.10--B.12)*/
  pi->gradient.m0_bar += wi_term * volume_j;
  pj->gradient.m0_bar += wj_term * volume_i;

  pi->gradient.grad_m0_bar_gradhterm += wi_dx_gradhterm * volume_j;
  pj->gradient.grad_m0_bar_gradhterm += wj_dx_gradhterm * volume_i;
  for (int i = 0; i < 3; i++) {
    pi->gradient.m1_bar[i] += dx[i] * wi_term * volume_j;
    pj->gradient.m1_bar[i] += -dx[i] * wj_term * volume_i;

    pi->gradient.grad_m0_bar[i] += wi_dx_term[i] * volume_j;
    pj->gradient.grad_m0_bar[i] += wj_dx_term[i] * volume_i;

    pi->gradient.grad_m1_bar_gradhterm[i] += dx[i] * wi_dx_gradhterm * volume_j;
    pj->gradient.grad_m1_bar_gradhterm[i] +=
        -dx[i] * wj_dx_gradhterm * volume_i;

    for (int j = 0; j < 3; j++) {
      pi->gradient.grad_m1_bar[i][j] += dx[j] * wi_dx_term[i] * volume_j;
      pj->gradient.grad_m1_bar[i][j] += -dx[j] * wj_dx_term[i] * volume_i;
    }
  }

  for (int j = 0; j < hydro_dimension_integer; j++) {
    for (int k = j; k < hydro_dimension_integer; k++) {
      /* Index of element jk in sym_matrix.elements */
      const int i = (j == k) ? j : hydro_dimension_integer - 1 + j + k;
      pi->gradient.m2_bar.elements[i] += dx[j] * dx[k] * wi_term * volume_j;
      pj->gradient.m2_bar.elements[i] += dx[j] * dx[k] * wj_term * volume_i;

      pi->gradient.grad_m2_bar_gradhterm.elements[i] +=
          dx[j] * dx[k] * wi_dx_gradhterm * volume_j;
      pj->gradient.grad_m2_bar_gradhterm.elements[i] +=
          dx[j] * dx[k] * wj_dx_gradhterm * volume_i;

      /* Own-kernel term for L^-1 */
      pi->L.elements[i] +=
          -dx[j] * dx[k] * wi_dx * hi_inv_dim_plus_one * r_inv * volume_j;
      pj->L.elements[i] +=
          -dx[j] * dx[k] * wj_dx * hj_inv_dim_plus_one * r_inv * volume_i;

      for (int l = 0; l < 3; l++) {
        pi->gradient.grad_m2_bar[l].elements[i] +=
            dx[j] * dx[k] * wi_dx_term[l] * volume_j;
        pj->gradient.grad_m2_bar[l].elements[i] +=
            dx[j] * dx[k] * wj_dx_term[l] * volume_i;
      }
    }
  }
}

/**
 * @brief Extra kernel gradient interaction between two particles
 * (non-symmetric)
 *
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void
hydro_runner_iact_nonsym_gradient_extra_kernel(
    struct part *restrict pi, struct part *restrict pj, const float dx[3],
    const float wi, const float wj, const float wi_dx, const float wj_dx) {

  /* Get r and 1/r. */
  const float r = sqrtf(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
  const float r_inv = r ? 1.0f / r : 0.0f;

  const float hi = pi->h;
  const float hi_inv = 1.0f / hi;                        /* 1/h */
  const float hi_inv_dim = pow_dimension(hi_inv);        /* 1/h^d */
  const float hi_inv_dim_plus_one = hi_inv_dim * hi_inv; /* 1/h^(d+1) */

  const float hj = pj->h;
  const float hj_inv = 1.0f / hj;                        /* 1/h */
  const float hj_inv_dim = pow_dimension(hj_inv);        /* 1/h^d */
  const float hj_inv_dim_plus_one = hj_inv_dim * hj_inv; /* 1/h^(d+1) */

  /* Volume elements */
  const float volume_j = pj->mass / pj->rho_evol;

  /* Mean ij kernel and gradients */
  const float wi_term = 0.5f * (wi * hi_inv_dim + wj * hj_inv_dim);
  float wi_dx_term[3];
  const float mean_dw_dr =
      0.5f * (wi_dx * hi_inv_dim_plus_one + wj_dx * hj_inv_dim_plus_one);
  wi_dx_term[0] = dx[0] * r_inv * mean_dw_dr;
  wi_dx_term[1] = dx[1] * r_inv * mean_dw_dr;
  wi_dx_term[2] = dx[2] * r_inv * mean_dw_dr;

  /* Grad-h term, dW/dh */
  const float wi_dx_gradhterm = -0.5f *
                                (hydro_dimension * wi + (r * hi_inv) * wi_dx) *
                                hi_inv_dim_plus_one;

  /* Geometric moments m_0, m_1, and m_2 (Sandnes+2025 Eqns. 24--26), their
   * gradients (Sandnes+2025 Eqns. B.10--B.12, initially we only construct the
   * first terms in Eqns. B.11 and B.12) and grad-h terms (from second term
   * in Eqn. 29 when used in Eqns. B.10--B.12)*/
  pi->gradient.m0_bar += wi_term * volume_j;

  pi->gradient.grad_m0_bar_gradhterm += wi_dx_gradhterm * volume_j;
  for (int i = 0; i < 3; i++) {
    pi->gradient.m1_bar[i] += dx[i] * wi_term * volume_j;

    pi->gradient.grad_m0_bar[i] += wi_dx_term[i] * volume_j;

    pi->gradient.grad_m1_bar_gradhterm[i] += dx[i] * wi_dx_gradhterm * volume_j;

    for (int j = 0; j < 3; j++) {
      pi->gradient.grad_m1_bar[i][j] += dx[j] * wi_dx_term[i] * volume_j;
    }
  }

  for (int j = 0; j < hydro_dimension_integer; j++) {
    for (int k = j; k < hydro_dimension_integer; k++) {
      /* Index of element jk in sym_matrix.elements */
      const int i = (j == k) ? j : hydro_dimension_integer - 1 + j + k;
      pi->gradient.m2_bar.elements[i] += dx[j] * dx[k] * wi_term * volume_j;

      pi->gradient.grad_m2_bar_gradhterm.elements[i] +=
          dx[j] * dx[k] * wi_dx_gradhterm * volume_j;

      /* Own-kernel term for L^-1 */
      pi->L.elements[i] +=
          -dx[j] * dx[k] * wi_dx * hi_inv_dim_plus_one * r_inv * volume_j;

      for (int l = 0; l < 3; l++) {
        pi->gradient.grad_m2_bar[l].elements[i] +=
            dx[j] * dx[k] * wi_dx_term[l] * volume_j;
      }
    }
  }
}

/**
 * @brief Finishes extra kernel parts of the gradient calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_end_gradient_extra_kernel(struct part *restrict p) {

  const float h = p->h;
  const float h_inv = 1.0f / h;                       /* 1/h */
  const float h_inv_dim = pow_dimension(h_inv);       /* 1/h^d */
  const float h_inv_dim_plus_one = h_inv_dim * h_inv; /* 1/h^(d+1) */

  /* Volume elements */
  const float volume = p->mass / p->rho_evol;

  /* Self contribution to geometric moments and gradients */
  p->gradient.m0_bar += volume * kernel_root * h_inv_dim;
  p->gradient.grad_m0_bar_gradhterm -=
      0.5f * volume * hydro_dimension * kernel_root * h_inv_dim_plus_one;

  /* Multiply dh/dr (Sandnes+2025 Eqn. 31) into grad-h terms (See second term
   * in Sandnes+2025 Eqn. 29) */
  for (int i = 0; i < 3; i++) {
    p->gradient.grad_m0_bar[i] +=
        p->gradient.grad_m0_bar_gradhterm * p->dh_norm_kernel[i];
    for (int j = 0; j < 3; j++) {
      p->gradient.grad_m1_bar[i][j] +=
          p->gradient.grad_m1_bar_gradhterm[j] * p->dh_norm_kernel[i];
    }
    for (int k = 0; k < sym_matrix_num_elements; k++) {
      p->gradient.grad_m2_bar[i].elements[k] +=
          p->gradient.grad_m2_bar_gradhterm.elements[k] * p->dh_norm_kernel[i];
    }
  }
}

/**
 * @brief The smallest standard deviation of the neighbour positions about
 * their centre of mass, in units of the kernel standard deviation h / 2.
 * Neighbours are weighted by the kernel function, as in the moments.
 *
 * For example, 0.5 means that in their thinnest direction the neighbours are
 * spread by half a kernel standard deviation about their centre of mass. It
 * is 1 in the bulk and approaches 0 for planar or linear
 * neighbourhoods.
 *
 * @param m0_bar The zeroth geometric moment.
 * @param m1_bar The first geometric moment.
 * @param m2_bar The second geometric moment.
 * @param h The smoothing length.
 */
__attribute__((always_inline)) INLINE static float
hydro_neighbourhood_thickness(const float m0_bar, const float m1_bar[3],
                              const struct sym_matrix *m2_bar, const float h) {

  /* Centre of mass of the neighbours, relative to the particle */
  double centre_of_mass[3] = {0., 0., 0.};
  for (int i = 0; i < hydro_dimension_integer; i++) {
    centre_of_mass[i] = m1_bar[i] / m0_bar;
  }

  /* Covariance of the neighbour positions about their centre of mass, in
   * units of (h / 2)^2 */
  float m2_bar_matrix[hydro_dimension_integer][hydro_dimension_integer];
  get_matrix_from_sym_matrix(m2_bar_matrix, m2_bar);
  const double inv_half_h_squared = 4. / (h * h);
  double covariance[3][3] = {{0.}};
  for (int i = 0; i < hydro_dimension_integer; i++) {
    for (int j = 0; j < hydro_dimension_integer; j++) {
      covariance[i][j] = (m2_bar_matrix[i][j] / m0_bar -
                          centre_of_mass[i] * centre_of_mass[j]) *
                         inv_half_h_squared;
    }
  }

  /* Smallest eigenvalue: the variance in the direction in which the
   * neighbours are least spread */
#if defined(HYDRO_DIMENSION_3D)
  double eigenvalues[3];
  matrix_3x3_symmetric_eigenvalues(covariance, eigenvalues);
  const double min_variance =
      fmin(fmin(eigenvalues[0], eigenvalues[1]), eigenvalues[2]);
#elif defined(HYDRO_DIMENSION_2D)
  const double mean = 0.5 * (covariance[0][0] + covariance[1][1]);
  const double half_diff = 0.5 * (covariance[0][0] - covariance[1][1]);
  const double min_variance =
      mean - sqrt(half_diff * half_diff + covariance[0][1] * covariance[0][1]);
#else
  const double min_variance = covariance[0][0];
#endif

  /* Avoid negative values from round-off for planar neighbourhoods */
  return sqrt(fmax(min_variance, 0.));
}

/**
 * @brief Vacuum boundary switch: 1 for vacuum boundary gradients, 0 for
 * linear-order reproducing kernel gradients.
 *
 * @param neighbourhood_thickness The neighbourhood thickness
 */
__attribute__((always_inline)) INLINE static float hydro_vacuum_switch(
    const float neighbourhood_thickness) {

  const float thickness_vac_min = 0.7f;
  const float thickness_vac_max = 0.8f;
  return fminf(fmaxf((thickness_vac_max - neighbourhood_thickness) /
                         (thickness_vac_max - thickness_vac_min),
                     0.f),
               1.f);
}

/**
 * @brief Set the linear-order reproducing kernel parameters to their
 * "defaults" and flag that the particle uses fallback, so that standard
 * kernel gradients are used.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_set_standard_kernel_gradients(struct part *restrict p) {

  p->force.A = 1.f;
  p->use_fallback = 1;
  p->vac_switch = 0.f;
  memset(p->force.B, 0.f, 3 * sizeof(float));
  memset(p->force.grad_A, 0.f, 3 * sizeof(float));
  memset(p->force.grad_B, 0.f, 3 * 3 * sizeof(float));
}

/**
 * @brief Prepare a particle for the force calculation.
 *
 * @param p The particle to act upon
 */
__attribute__((always_inline)) INLINE static void
hydro_prepare_force_extra_kernel(struct part *restrict p) {

  /* Use standard kernel gradients if the particle uses fallback */
  if (p->use_fallback) {
    hydro_set_standard_kernel_gradients(p);
    return;
  }

  /* Add second terms in Sandnes+2025 Eqns. B.11 and B.12 to complete the
   * geometric moment gradients */
  for (int i = 0; i < 3; i++) {
    p->gradient.grad_m1_bar[i][i] += p->gradient.m0_bar;
  }

  for (int j = 0; j < hydro_dimension_integer; j++) {
    for (int k = j; k < hydro_dimension_integer; k++) {
      /* Index of element jk in sym_matrix.elements */
      const int i = (j == k) ? j : hydro_dimension_integer - 1 + j + k;
      p->gradient.grad_m2_bar[j].elements[i] += p->gradient.m1_bar[k];
      p->gradient.grad_m2_bar[k].elements[i] += p->gradient.m1_bar[j];
    }
  }

  /* Correction matrix for the vacuum boundary gradients, regularised as for
   * m2_bar below */
  const struct sym_matrix L_inv = p->L;
  int L_regularised = 0;
  const int L_inversion_failed = sym_matrix_invert_regularised(
      &p->L, &L_inv, const_remix_max_condition_number, &L_regularised);
  if (L_inversion_failed) {
    hydro_set_standard_kernel_gradients(p);
    return;
  }

  /* Inverse of symmetric geometric moment m_2 (bar) */
  struct sym_matrix m2_bar_inv;
  /* Make m2_bar dimensionless for calculation of inverse */
  struct sym_matrix m2_bar_over_h2;
  for (int i = 0; i < sym_matrix_num_elements; i++) {
    m2_bar_over_h2.elements[i] = p->gradient.m2_bar.elements[i] / (p->h * p->h);
  }
  /* Regularise the inverse in directions in which the neighbourhood is
   * (nearly) degenerate, e.g. planar or filamentary configurations, and use
   * standard kernel gradients if m2_bar cannot be inverted at all */
  int regularised = 0;
  if (sym_matrix_invert_regularised(&m2_bar_inv, &m2_bar_over_h2,
                                    const_remix_max_condition_number,
                                    &regularised)) {
    hydro_set_standard_kernel_gradients(p);
    return;
  }

  const float neighbourhood_thickness = hydro_neighbourhood_thickness(
      p->gradient.m0_bar, p->gradient.m1_bar, &p->gradient.m2_bar, p->h);
  p->vac_switch = hydro_vacuum_switch(neighbourhood_thickness);
  for (int i = 0; i < sym_matrix_num_elements; i++) {
    m2_bar_inv.elements[i] /= (p->h * p->h);
  }

  /* Components for constructing linear-order kernel's A and B (Sandnes+2025
   * Eqns. 22 and 23), and gradients (Eqns. B.8 and B.9) that are calculated
   * with sym_matrix functions from combinations of geometric moments and
   * their gradients */
  float m2_bar_inv_mult_m1_bar[3] = {0.f};
  float m2_bar_inv_mult_grad_m1_bar[3][3] = {{0.f}};
  float ABA_mult_m1_bar[3][3] = {{0.f}};

  sym_matrix_multiply_by_vector(m2_bar_inv_mult_m1_bar, &m2_bar_inv,
                                p->gradient.m1_bar);
  for (int i = 0; i < 3; i++) {
    sym_matrix_multiply_by_vector(m2_bar_inv_mult_grad_m1_bar[i], &m2_bar_inv,
                                  p->gradient.grad_m1_bar[i]);

    /* (m2_bar_inv grad_m2_bar m2_bar_inv) m1_bar, as matrix-vector products */
    float grad_m2_bar_mult_vec[3] = {0.f};
    sym_matrix_multiply_by_vector(grad_m2_bar_mult_vec,
                                  &p->gradient.grad_m2_bar[i],
                                  m2_bar_inv_mult_m1_bar);
    sym_matrix_multiply_by_vector(ABA_mult_m1_bar[i], &m2_bar_inv,
                                  grad_m2_bar_mult_vec);
  }

  /* Linear-order reproducing kernel's A and B components (Sandnes+2025
   * Eqns. 22 and 23) and gradients (Eqns. B.8 and B.9) */
  float A, B[3], grad_A[3], grad_B[3][3];

  /* Calculate A (Sandnes+2025 Eqn. 22) */
  A = p->gradient.m0_bar;
  for (int i = 0; i < 3; i++) {
    A -= m2_bar_inv_mult_m1_bar[i] * p->gradient.m1_bar[i];
  }
  A = 1.f / A;

  /* Calculate B (Sandnes+2025 Eqn. 23) */
  for (int i = 0; i < 3; i++) {
    B[i] = -m2_bar_inv_mult_m1_bar[i];
  }

  /* Calculate grad A (Sandnes+2025 Eqn. B.8) */
  for (int i = 0; i < 3; i++) {
    grad_A[i] = p->gradient.grad_m0_bar[i];

    for (int j = 0; j < 3; j++) {
      grad_A[i] +=
          -2 * m2_bar_inv_mult_m1_bar[j] * p->gradient.grad_m1_bar[i][j] +
          ABA_mult_m1_bar[i][j] * p->gradient.m1_bar[j];
    }

    grad_A[i] *= -A * A;
  }

  /* Calculate grad B (Sandnes+2025 Eqn. B.9) */
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      grad_B[j][i] = -m2_bar_inv_mult_grad_m1_bar[j][i] + ABA_mult_m1_bar[j][i];
    }
  }

  /* Store final values */
  p->force.A = A;
  memcpy(p->force.B, B, 3 * sizeof(float));
  memcpy(p->force.grad_A, grad_A, 3 * sizeof(float));
  memcpy(p->force.grad_B, grad_B, 3 * 3 * sizeof(float));
}

/**
 * @brief Pairwise gradient fallback: 1 for standard kernel gradients for both
 * particles of a pair whose gradients disagree, measured by the gradient ratio
 * max(|Gi|, |Gj|) / min(|Gi|, |Gj|). The switch ramps from 0 to 1 as the ratio
 * goes from 10 to 100.
 *
 * @param Gi The gradient for particle i.
 * @param Gj The gradient for particle j.
 */
__attribute__((always_inline)) INLINE static float
hydro_pairwise_gradient_fallback(const float Gi[3], const float Gj[3]) {

  const float Gi_norm = sqrtf(Gi[0] * Gi[0] + Gi[1] * Gi[1] + Gi[2] * Gi[2]);
  const float Gj_norm = sqrtf(Gj[0] * Gj[0] + Gj[1] * Gj[1] + Gj[2] * Gj[2]);
  const float G_min = fminf(Gi_norm, Gj_norm);
  const float G_max = fmaxf(Gi_norm, Gj_norm);
  if (G_min == 0.f) {
    return (G_max > 0.f) ? 1.f : 0.f;
  }

  const float gradient_ratio = G_max / G_min;
  const float gradient_ratio_min = 10.f;
  const float gradient_ratio_max = 100.f;
  return fminf(fmaxf((gradient_ratio - gradient_ratio_min) /
                         (gradient_ratio_max - gradient_ratio_min),
                     0.f),
               1.f);
}

/**
 * @brief Set gradient terms for linear-order reproducing kernel.
 *
 * Note `G` here corresponds to `d/dr tilde{mathcal{W}}` in Sandnes et
 * al.(2025). These are used in the REMIX equations of motion (Sandnes+2025
 * Eqns. 14--16).
 *
 * @param Gi (return) Kernel gradient for first particle.
 * @param Gj (return) Kernel gradient for second particle.
 * @param pi First particle.
 * @param pj Second particle.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param wi The value of the unmodified kernel function W(r, hi) * hi^d.
 * @param wj The value of the unmodified kernel function W(r, hj) * hj^d.
 * @param wi_dx The norm of the gradient of wi: dW(r, hi)/dr * hi^(d+1).
 * @param wj_dx The norm of the gradient of wj: dW(r, hj)/dr * hj^(d+1).
 */
__attribute__((always_inline)) INLINE static void hydro_set_Gi_Gj_forceloop(
    float Gi[3], float Gj[3], const struct part *restrict pi,
    const struct part *restrict pj, const float dx[3], const float wi,
    const float wj, const float wi_dx, const float wj_dx) {

  /* Get r and 1/r. */
  const float r = sqrtf(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
  const float r_inv = r ? 1.0f / r : 0.0f;

  const float hi = pi->h;
  const float hi_inv = 1.0f / hi;                        /* 1/h */
  const float hi_inv_dim = pow_dimension(hi_inv);        /* 1/h^d */
  const float hi_inv_dim_plus_one = hi_inv_dim * hi_inv; /* 1/h^(d+1) */

  const float hj = pj->h;
  const float hj_inv = 1.0f / hj;                        /* 1/h */
  const float hj_inv_dim = pow_dimension(hj_inv);        /* 1/h^d */
  const float hj_inv_dim_plus_one = hj_inv_dim * hj_inv; /* 1/h^(d+1) */

  const float wi_dr = hi_inv_dim_plus_one * wi_dx;
  const float wj_dr = hj_inv_dim_plus_one * wj_dx;

  /* Standard kernel gradients, without grad-h terms, for fallback */
  float Gi_standard[3], Gj_standard[3];
  for (int i = 0; i < 3; i++) {
    Gi_standard[i] = wi_dr * dx[i] * r_inv;
    Gj_standard[i] = -wj_dr * dx[i] * r_inv;
  }

  if ((pi->use_fallback) || (pj->use_fallback)) {
    /* If one or both particles use fallback, revert to standard kernel grads */
    memcpy(Gi, Gi_standard, 3 * sizeof(float));
    memcpy(Gj, Gj_standard, 3 * sizeof(float));

    return;
  }

  /* Mean ij kernels and gradients with grad-h terms */
  const float wi_term = 0.5f * (wi * hi_inv_dim + wj * hj_inv_dim);
  const float wj_term = wi_term;
  float wi_dx_term[3], wj_dx_term[3];

  /* Get linear-order reproducing kernel's A and B components (Sandnes+2025
   * Eqns. 22 and 23) and gradients (Eqns. B.8 and B.9) */
  const float Ai = pi->force.A;
  const float Aj = pj->force.A;
  float grad_Ai[3], grad_Aj[3], Bi[3], Bj[3], grad_Bi[3][3], grad_Bj[3][3];
  memcpy(grad_Ai, pi->force.grad_A, 3 * sizeof(float));
  memcpy(grad_Aj, pj->force.grad_A, 3 * sizeof(float));
  memcpy(Bi, pi->force.B, 3 * sizeof(float));
  memcpy(Bj, pj->force.B, 3 * sizeof(float));
  memcpy(grad_Bi, pi->force.grad_B, 3 * 3 * sizeof(float));
  memcpy(grad_Bj, pj->force.grad_B, 3 * 3 * sizeof(float));

  for (int i = 0; i < 3; i++) {

    /* Assemble Sandnes+2025 Eqn. 29 */
    const float mean_dw_dr =
        0.5f * (wi_dx * hi_inv_dim_plus_one + wj_dx * hj_inv_dim_plus_one);
    wi_dx_term[i] = dx[i] * r_inv * mean_dw_dr;
    wj_dx_term[i] = -wi_dx_term[i];

    wi_dx_term[i] += -0.5f * (hydro_dimension * wi + (r * hi_inv) * wi_dx) *
                     hi_inv_dim_plus_one * pi->dh_norm_kernel[i];
    wj_dx_term[i] += -0.5f * (hydro_dimension * wj + (r * hj_inv) * wj_dx) *
                     hj_inv_dim_plus_one * pj->dh_norm_kernel[i];

    /* Assemble Sandnes+2025 Eqn. 28 */
    Gi[i] = Ai * wi_dx_term[i] + grad_Ai[i] * wi_term + Ai * Bi[i] * wi_term;
    Gj[i] = Aj * wj_dx_term[i] + grad_Aj[i] * wj_term + Aj * Bj[i] * wj_term;

    for (int j = 0; j < 3; j++) {
      Gi[i] += Ai * Bi[j] * dx[j] * wi_dx_term[i] +
               grad_Ai[i] * Bi[j] * dx[j] * wi_term +
               Ai * grad_Bi[i][j] * dx[j] * wi_term;

      Gj[i] += -(Aj * Bj[j] * dx[j] * wj_dx_term[i] +
                 grad_Aj[i] * Bj[j] * dx[j] * wj_term +
                 Aj * grad_Bj[i][j] * dx[j] * wj_term);
    }
  }

  /* Vacuum boundary switch, the larger of the pair */
  const float vacuum_switch = fmaxf(pi->vac_switch, pj->vac_switch);

  /* Apply switch to vacuum boundary kernels */
  float Li_dx[3] = {0.f, 0.f, 0.f};
  float Lj_dx[3] = {0.f, 0.f, 0.f};
  sym_matrix_multiply_by_vector(Li_dx, &pi->L, dx);
  sym_matrix_multiply_by_vector(Lj_dx, &pj->L, dx);
  for (int i = 0; i < 3; i++) {
    const float Gi_vac = Li_dx[i] * r_inv * wi_dr;
    const float Gj_vac = -Lj_dx[i] * r_inv * wj_dr;
    Gi[i] = (1.f - vacuum_switch) * Gi[i] + vacuum_switch * Gi_vac;
    Gj[i] = (1.f - vacuum_switch) * Gj[i] + vacuum_switch * Gj_vac;
  }

  /* Apply pairwise gradient fallback */
  const float pairwise_gradient_fallback =
      hydro_pairwise_gradient_fallback(Gi, Gj);
  for (int i = 0; i < 3; i++) {
    Gi[i] = (1.f - pairwise_gradient_fallback) * Gi[i] +
            pairwise_gradient_fallback * Gi_standard[i];
    Gj[i] = (1.f - pairwise_gradient_fallback) * Gj[i] +
            pairwise_gradient_fallback * Gj_standard[i];
  }
}

#endif /* SWIFT_REMIX_HYDRO_KERNELS_H */
