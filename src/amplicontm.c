/*
    Amplicon3 calculates melting temperatures for amplicons.
    Copyright (c) 2021-2027 Andreas Untergasser

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.

    ----------------------------------------------------------------

    Amplicon3 is based on MeltPolymer.c from the DECIPHER package
    created by Erik Wright. DECIPHER is GPL-3 licensed.
*/

#include <stdlib.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include <ctype.h>
#include "amplicontm.h"

#include <stdio.h>


void free_amplicon_result(amplicon_result *amp_res) {
    if (amp_res->seq != NULL) {
        free(amp_res->seq);
    }
    if (amp_res->temps != NULL) {
        free(amp_res->temps);
    }
    if (amp_res->pos_prob != NULL) {
        free(amp_res->pos_prob);
    }
    if (amp_res->melt != NULL) {
        free(amp_res->melt);
    }
    if (amp_res->deriv != NULL) {
        free(amp_res->deriv);
    }
    amp_res->seq = NULL;
    amp_res->temps = NULL;
    amp_res->pos_prob = NULL;
    amp_res->melt = NULL;
    amp_res->deriv = NULL;
}

void amp_init_memory_blocks(void **memory_blocks, int max_memory_blocks) {
    for (int i = 0 ; i < max_memory_blocks ; i++) {
        memory_blocks[i] = NULL;
    }
}

void *amp_malloc(void **memory_blocks, int *num_memory_blocks, size_t num_bytes) {
    *num_memory_blocks = (*num_memory_blocks) + 1;
    memory_blocks[*num_memory_blocks] = malloc(num_bytes);
    return memory_blocks[*num_memory_blocks];
}

void amp_free_memory_blocks(void **memory_blocks, int num_memory_blocks) {
    for (int i = 0 ; i < num_memory_blocks ; i++) {
        free(memory_blocks[i + 1]);
    }
}

void amp_zero_int(int *int_array, int num_elem) {
    if (int_array == NULL) {
        return;
    }
    for(int i = 0 ; i < num_elem ; i++) {
        int_array[i] = 0;
    }
}

void amp_zero_double(double *double_array, int num_elem) {
    if (double_array == NULL) {
        return;
    }
    for(int i = 0 ; i < num_elem ; i++) {
        double_array[i] = 0.0;
    }
}


/* See amplicontm.h */
amplicon_result amplicontm(const  char *given_seq,
                           double salt_conc,
                           double divalent_conc,
                           double dntp_conc,
                           double dmso_conc,
                           double dmso_fact,
                           double formamide_conc,
                           amp_tm_parameters_type  tm_method,
                           amp_salt_correction_type salt_corrections,
                           amp_tm_formula_type tm_formula,
                           int output_format) {
    int i, j;
    int max_memory_blocks = 15;
    int num_memory_blocks = 0;
    double salt_corr = 0.0;
    double deriv_last_minimum = 0.0;
    void *memory_blocks[max_memory_blocks];
    amp_init_memory_blocks(memory_blocks, max_memory_blocks);

    // Initialize return structure
    amplicon_result amp_res;
    amp_res.amp_error = 0;
    amp_res.salt_conc = salt_conc;
    amp_res.divalent_conc = divalent_conc;
    amp_res.dntp_conc = dntp_conc;
    amp_res.dmso_conc = dmso_conc;
    amp_res.dmso_fact = dmso_fact;
    amp_res.formamide_conc = formamide_conc;
    amp_res.seq_len = 0;
    amp_res.seq = NULL;
    amp_res.gc_content = 0.0;
    amp_res.num_temps = 0;
    amp_res.temps = NULL;
    amp_res.pos_prob = NULL;
    amp_res.melt = NULL;
    amp_res.deriv = NULL;
    amp_res.num_melt_points = 0;
    for (i = 0; i < 10; i++) {
      amp_res.melt_points[i] = -10.0;
    }

    /* From here on in mol/l; the fields of amp_res stay in mM */
    salt_conc /= 1000.0;
    divalent_conc /= 1000.0;
    dntp_conc /= 1000.0;

    // Check Input
    if (tm_method != breslauer_amp && tm_method != santalucia_amp) {
        amp_res.amp_error = 8;
        return amp_res;
    }
    if (tm_method == breslauer_amp) {
        amp_res.amp_error = 5;
        return amp_res;
    }
    if (salt_corrections != schildkraut_salt_amp && salt_corrections != santalucia_salt_amp && salt_corrections != owczarzy_salt_amp) {
        amp_res.amp_error = 8;
        return amp_res;
    }
    if (salt_corrections == owczarzy_salt_amp) {
        amp_res.amp_error = 4;
        return amp_res;
    }
    /* The negated tests also reject NaN */
    if (!(salt_conc >= 0.0) || !(divalent_conc >= 0.0) || !(dntp_conc >= 0.0)
        || isnan(dmso_conc) || isnan(dmso_fact) || isnan(formamide_conc)) {
        amp_res.amp_error = 9;
        return amp_res;
    }
    /* The limit applies to the sodium equivalent, which includes the divalent
       cations not bound by dNTPs. 3.795 is 120 / sqrt(1000), the factor of
       divalent_to_monovalent() in oligotm.c for mol/l instead of mM; the
       conversion of salt_conc below has to use the same. */
    double sodium_equivalent = salt_conc;
    if (divalent_conc > dntp_conc) {
        sodium_equivalent += sqrt(divalent_conc - dntp_conc) * 3.795;
    }
    if (sodium_equivalent < 0.01) {
        amp_res.amp_error = 2;
        return amp_res;
    }

    int given_seq_len = strlen(given_seq);
    int num_gc = 0;
    amp_res.seq = (char *) malloc(sizeof(char) * (given_seq_len + 1));
    if (amp_res.seq == NULL) {
        amp_res.amp_error = 1;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }
    for (i = 0 ; i < given_seq_len ; i++) {
        amp_res.seq[amp_res.seq_len]=(char) toupper((unsigned char) given_seq[i]);
        /* Only A, C, G and T are kept: for any other character seq_len does
           not move on, so the next one overwrites it. C and G fall
           through. */
        switch(amp_res.seq[amp_res.seq_len]) {
            case 'C':
            case 'G':
                num_gc++;
            case 'A':
            case 'T':
                amp_res.seq_len++;
                break;
        }
    }
    amp_res.seq[amp_res.seq_len] = '\0';
    if (amp_res.seq_len == 0) {
        amp_res.amp_error = 6;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }
    if (amp_res.seq_len < AMP_MIN_LENGTH) {
        amp_res.amp_error = 7;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }
    amp_res.gc_content = 100.0 * num_gc / amp_res.seq_len;

    if (tm_formula == bolton_amp) {
        /* Only the divalent cations not bound by dNTPs count, as in
           divalent_to_monovalent() used by long_seq_tm() in primer3. Its
           factor is 120 for mM, that is 120 / sqrt(1000) for mol/l. */
        double free_divalent = 0.0;
        if (divalent_conc > dntp_conc) {
            free_divalent = divalent_conc - dntp_conc;
        }
        amp_res.melt_points[0] = 81.5 - amp_res.dmso_conc * amp_res.dmso_fact
                                  + (0.453 * amp_res.gc_content / 100.0 - 2.88) * amp_res.formamide_conc
                                  + 16.6 * (log10(salt_conc + sqrt(free_divalent) * (120.0 / sqrt(1000.0))))
                                  + 0.41 * amp_res.gc_content
                                  - 600.0 / amp_res.seq_len;
        amp_res.num_melt_points = 1;
        return amp_res;
    }

    // Translate sequence to array positions
    int *base_codes = (int *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(int) * amp_res.seq_len);
    if (base_codes == NULL) {
        amp_res.amp_error = 1;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }
    for (i = 0; i < amp_res.seq_len; i++) {
        switch(amp_res.seq[i]) {
            case 'A':
                base_codes[i] = 0;
                break;
            case 'C':
                base_codes[i] = 1;
                break;
            case 'G':
                base_codes[i] = 2;
                break;
            case 'T':
                base_codes[i] = 3;
                break;
        }
    }

    // Keep the range in step with temp in test/a3_run_decipher.r
    amp_res.num_temps = 1000 - 600 + 1;  // Max Temp, Min Temp, incl. last
    amp_res.temps = (double *) malloc(sizeof(double) * amp_res.num_temps);
    if ((amp_res.seq == NULL) || (amp_res.temps == NULL)) {
        amp_res.amp_error = 1;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }
    for (i = 0; i < amp_res.num_temps; i++) {
        amp_res.temps[i] = (600.0 + i) / 10;  // Min Temp
    }
    double *temps = amp_res.temps;

    double *curve = NULL;
    if (output_format == 0) {
        // list element for each temperature * sequence position
        amp_res.pos_prob = (double *) malloc(sizeof(double) * amp_res.num_temps * amp_res.seq_len);
        if (amp_res.pos_prob == NULL) {
            amp_res.amp_error = 1;
            amp_free_memory_blocks(memory_blocks, num_memory_blocks);
            return amp_res;
        }
        amp_zero_double(amp_res.pos_prob, amp_res.num_temps * amp_res.seq_len);
        curve = amp_res.pos_prob;
    } else {
        // list element for each temperature
        amp_res.melt = (double *) malloc(sizeof(double) * amp_res.num_temps);
        amp_res.deriv = (double *) malloc(sizeof(double) * amp_res.num_temps);
        if ((amp_res.melt == NULL) || (amp_res.deriv == NULL)) {
            amp_res.amp_error = 1;
            amp_free_memory_blocks(memory_blocks, num_memory_blocks);
            return amp_res;
        }
        amp_zero_double(amp_res.melt, amp_res.num_temps);
        amp_zero_double(amp_res.deriv, amp_res.num_temps);
        curve = amp_res.melt;
    }

    /* The model: each base pair is closed or open, and each conformation of
       the whole amplicon has a weight, the product of
         Beta         once, if any pair is closed: the strands have to meet
         s_11[x][y]   for two closed neighbors with the bases x and y
         s_end[x]     for each end of a helix of two or more pairs
         s_010[x]     for a closed pair between two open ones
         sigma * loop_length_factor * loop_ratio^(m - 1)
                      for m open pairs between two helices
       Open pairs at the ends of the amplicon cost nothing. */
    double alpha = 2.15; // Blossey & Carlon, 2003
    double sigma = 1.26e-4; // Blossey & Carlon, 2003
    double Beta = 1e-7; // between 10^-6 and 10^-8
    double rescale_limit = 1e1; // rescaling threshold
    double rescale_factor = 1e-1; // rescaling factor
    double rescale_inverse = 1e1;

    // [A C G T]
    // [0 1 2 3]
    double dH[4][4];
    double dH_end[4];
    double dH_010[4];
    double dS[4][4];
    double dS_end[4];
    double dS_010[4];

    // Unified NN parameters (SantaLucia, 1998)
    dH[0][0] = -7.9;   // AA
    dH[0][1] = -8.4;   // AC
    dH[0][2] = -7.8;   // AG
    dH[0][3] = -7.2;   // AT
    dH[1][0] = -8.5;   // CA
    dH[1][1] = -8.0;   // CC
    dH[1][2] = -10.6;  // CG
    dH[1][3] = -7.8;   // CT
    dH[2][0] = -8.2;   // GA
    dH[2][1] = -9.8;   // GC
    dH[2][2] = -8.0;   // GG
    dH[2][3] = -8.4;   // GT
    dH[3][0] = -7.2;   // TA
    dH[3][1] = -8.2;   // TC
    dH[3][2] = -8.5;   // TG
    dH[3][3] = -7.9;   // TT

    dH_end[0] = 2.3;   // A
    dH_end[1] = 0.1;   // C
    dH_end[2] = 0.1;   // G
    dH_end[3] = 2.3;   // T

    dH_010[0] = -4.54; // A
    dH_010[1] = -4.54; // C
    dH_010[2] = -4.54; // G
    dH_010[3] = -4.54; // T

    dS[0][0] = -22.2;  // AA
    dS[0][1] = -22.4;  // AC
    dS[0][2] = -21.0;  // AG
    dS[0][3] = -20.4;  // AT
    dS[1][0] = -22.7;  // CA
    dS[1][1] = -19.9;  // CC
    dS[1][2] = -27.2;  // CG
    dS[1][3] = -21.0;  // CT
    dS[2][0] = -22.2;  // GA
    dS[2][1] = -24.4;  // GC
    dS[2][2] = -19.9;  // GG
    dS[2][3] = -22.4;  // GT
    dS[3][0] = -21.3;  // TA
    dS[3][1] = -22.2;  // TC
    dS[3][2] = -22.7;  // TG
    dS[3][3] = -22.2;  // TT

    dS_end[0] =  4.1;  // A
    dS_end[1] = -2.8;  // C
    dS_end[2] = -2.8;  // G
    dS_end[3] =  4.1;  // T

    dS_010[0] = -20.2; // A
    dS_010[1] = -20.2; // C
    dS_010[2] = -20.2; // G
    dS_010[3] = -20.2; // T

    if (salt_corrections != owczarzy_salt_amp) {
        if ((divalent_conc > 0.0) && (dntp_conc >= 0.0) && (divalent_conc > dntp_conc)) {
            salt_conc += sqrt(divalent_conc - dntp_conc) * 3.795;
        }
    }

    double RT, s_11[4][4], s_end[4], s_010[4], Q_tot;
    double p_closed;
    /* The weight of m open pairs between two helices is sigma times (2 * m +
       3)^-alpha. loop_length_factor is this power for m = 1, loop_length_factor
       * loop_ratio that for m = 2. Every further pair counts loop_ratio again:
       less than the formula gives, but one multiplication replaces the sum over
       all earlier helices. */
    double loop_length_factor = pow(5, -alpha);
    double loop_ratio = pow(7, -alpha)/loop_length_factor;
    int num_rescales, seq_len, missing_rescales;
    seq_len = amp_res.seq_len;

    // variables for interpolating plateaus when output_format!=0
    double slope;

    int *temp_index_stack = (int *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(int) * amp_res.num_temps);
    amp_zero_int(temp_index_stack, amp_res.num_temps);

    /* Sums of the weights of all conformations of the part between one end of
       the amplicon and pair b. The digits are the states of two neighbors in
       the direction of the recursion, 0 = open, 1 = closed:
         U_01[i]      b is closed and the pair before it open; the weight of b
                      is still missing, it depends on the next pair
         U_11[i]      b and the pair before it are closed; s_end is still
                      missing if the helix ends at b
         V_10[i + 1]  b is closed and the next pair open; V_10[0] stands for no
                      closed pair at all
       _LR runs from the left with b = i, _RL from the right with b =
       seq_len - 1 - i. The index of V_10 is one higher than that of U. */
    double *V_10_LR = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * (seq_len + 1));
    double *U_01_LR = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * seq_len);
    double *U_11_LR = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * seq_len);
    int *rescales = (int *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(int) * seq_len);
    double *V_10_RL = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * (seq_len + 1));
    double *U_01_RL = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * seq_len);
    double *U_11_RL = (double *) amp_malloc(memory_blocks, &num_memory_blocks, sizeof(double) * seq_len);

    if (temp_index_stack == NULL || V_10_LR == NULL || U_01_LR == NULL || U_11_LR == NULL ||
        rescales == NULL || V_10_RL == NULL || U_01_RL == NULL || U_11_RL == NULL) {
        amp_res.amp_error = 1;
        amp_free_memory_blocks(memory_blocks, num_memory_blocks);
        return amp_res;
    }

    /* Schildkraut shifts the temperature instead of changing the entropy:
       with salt_conc = 1 the terms 0.368 * log(salt_conc) below are 0 */
    if (salt_corrections == schildkraut_salt_amp) {
        salt_corr = 16.6 * log10(salt_conc);
        salt_conc = 1.0;
    }

    int temp_index_stack_top = 2, temp_index = 0, temp_phase = 0;
    /* Each pass calculates one temperature, index temp_index; output_format 0
       calculates all of them. Otherwise first the lowest and the highest, then
       the middle (temp_index_stack[temp_index_stack_top]) of the interval from
       temp_index_stack[0] to the entry below the top, whose ends are known. If
       the curve falls by less than 0.001 per degree from temp_index_stack[0]
       to the middle, the values between are interpolated: the curve only
       falls, so a flat part contains no melting point. Finished when
       temp_index_stack_top is 1. */
    while (temp_index_stack_top > 1) {
        if (output_format==0) {
            if (temp_index == amp_res.num_temps)
                break;
        } else { // stack-based iteration
            if (temp_phase < 2) { // initialize values
                if (temp_phase!=0) { // second temp
                    if (amp_res.num_temps ==1 ) // only one temp
                        break;
                    temp_index = amp_res.num_temps - 1; // last temp
                }
                temp_phase++;
            } else {
                if (temp_phase==2) {
                    if (amp_res.num_temps == 2) // only two temps
                        break;
                    // initialize values
                    temp_index_stack[0] = 0;
                    temp_index_stack[1] = amp_res.num_temps - 1;
                    temp_phase++;
                }
                temp_index_stack[temp_index_stack_top] = (temp_index_stack[temp_index_stack_top - 1] - temp_index_stack[0])/2 + temp_index_stack[0];
                if (temp_index_stack[temp_index_stack_top]==temp_index_stack[0]) {
                    temp_index_stack[0] = temp_index_stack[temp_index_stack_top - 1];
                    temp_index_stack_top = temp_index_stack_top - 1;
                    continue;
                }
                temp_index = temp_index_stack[temp_index_stack_top];
            }
        }

        /* DMSO, formamide and the Schildkraut correction shift the melting
           points, so the model is calculated at temps[temp_index] minus this
           shift: if DMSO lowers the Tm by 3 C, at temps[temp_index] + 3 C. The
           same expression stands in the three formulas below. 1.9871 is the gas
           constant of DECIPHER, with which the results are compared; it differs
           from oligotm.c on purpose. */
        RT = 1.9871*(273.15 + amp_res.dmso_conc * amp_res.dmso_fact - salt_corr
                            - (0.453 * amp_res.gc_content / 100.0 - 2.88) * amp_res.formamide_conc
                            + temps[temp_index]);
        // statistical weights
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                // statistical weight = exp(-dG/RT)
                s_11[i][j] = exp((-1000*dH[i][j] +
                                  (273.15 + amp_res.dmso_conc * amp_res.dmso_fact - salt_corr
                                   - (0.453 * amp_res.gc_content / 100.0 - 2.88) * amp_res.formamide_conc + temps[temp_index])
                                  * (dS[i][j] + 0.368*log(salt_conc))) / RT);
            }
        }
        for (i = 0; i < 4; i++) {
            s_end[i] = exp((-1000*dH_end[i] +
                            (273.15 + amp_res.dmso_conc * amp_res.dmso_fact - salt_corr
                             - (0.453 * amp_res.gc_content / 100.0 - 2.88) * amp_res.formamide_conc + temps[temp_index])
                            * (dS_end[i] + 0.368*log(salt_conc))) / RT);
            s_010[i] = exp((-1000*dH_010[i] +
                             (273.15 + amp_res.dmso_conc * amp_res.dmso_fact - salt_corr
                              - (0.453 * amp_res.gc_content / 100.0 - 2.88) * amp_res.formamide_conc + temps[temp_index])
                             * (dS_010[i] + 0.368*log(salt_conc))) / RT);
        }

        // initialize to zero
        amp_zero_double(V_10_LR, seq_len + 1);
        amp_zero_double(U_01_LR, seq_len);
        amp_zero_double(U_11_LR, seq_len);
        amp_zero_int(rescales, seq_len);

        // initialize according to Tostesen (2003)
        num_rescales = 0; // current rescaling exponent
        V_10_LR[0] = 1;
        V_10_LR[1] = Beta*s_010[base_codes[0]];
        U_01_LR[1] = Beta;
        U_11_LR[1] = Beta*s_end[base_codes[0]]*s_11[base_codes[0]][base_codes[1]];
        V_10_LR[2] = s_010[base_codes[1]]*U_01_LR[1] + s_end[base_codes[1]]*U_11_LR[1];
        Q_tot = V_10_LR[0] + V_10_LR[1] + V_10_LR[2];

        // recursive loop according to Tostesen (2003)
        for (i = 2; i < seq_len; i++) {
            U_01_LR[i] = Beta*V_10_LR[0];

            /* The loops in front of pair i: those of the last step, one pair
               longer; below, the new ones of one open pair (i - 1) */
            if (i > 2)
                U_01_LR[i] += loop_ratio*(U_01_LR[i - 1] - U_01_LR[i]);
            /* V_10_LR[i - 1] is from step i - 2 and lacks the rescaling of
               step i - 1; missing_rescales is 0 or 1 */
            missing_rescales = num_rescales - rescales[i - 2];
            switch (missing_rescales) {
                case 0:
                    U_01_LR[i] += V_10_LR[i - 1]*sigma*loop_length_factor;
                    break;
                case -1:
                    U_01_LR[i] += V_10_LR[i - 1]*rescale_inverse*sigma*loop_length_factor;
                    break;
                default:
                    U_01_LR[i] += V_10_LR[i - 1]*pow(rescale_factor, missing_rescales)*sigma*loop_length_factor;
                    break;
            }

            U_11_LR[i] = s_11[base_codes[i - 1]][base_codes[i]]*(U_01_LR[i - 1]*s_end[base_codes[i - 1]] + U_11_LR[i - 1]);
            V_10_LR[i + 1] = s_010[base_codes[i]]*U_01_LR[i] + s_end[base_codes[i]]*U_11_LR[i];
            Q_tot += V_10_LR[i + 1];

            /* The sums can leave the range of double. Above rescale_limit the
               values of this step, V_10_LR[0] and Q_tot are therefore
               multiplied by rescale_factor. rescales[i] is the number of times
               so far: the values of step i are the true ones times
               rescale_factor^rescales[i]. Not in the last steps, because the
               recursion from the right starts there without a factor. */
            if (Q_tot > rescale_limit && i < seq_len - 3) {
                num_rescales++;
                rescales[i] = num_rescales;

                Q_tot *= rescale_factor;
                V_10_LR[i + 1] *= rescale_factor;
                U_01_LR[i] *= rescale_factor;
                U_11_LR[i] *= rescale_factor;
                V_10_LR[0] *= rescale_factor;
            } else {
                rescales[i] = num_rescales;
            }
        }

        // repeat the recursion from right-to-left
        // NOTE:  sequence complementation is unnecessary

        // initialize to zero
        amp_zero_double(V_10_RL, seq_len + 1);
        amp_zero_double(U_01_RL, seq_len);
        amp_zero_double(U_11_RL, seq_len);

        // initialize according to Tostesen (2003)
        V_10_RL[0] = 1;
        V_10_RL[1] = Beta*s_010[base_codes[seq_len - 1]];
        U_01_RL[1] = Beta;
        U_11_RL[1] = Beta*s_end[base_codes[seq_len - 1]]*s_11[base_codes[seq_len - 2]][base_codes[seq_len - 1]];
        V_10_RL[2] = s_010[base_codes[seq_len - 2]]*U_01_RL[1] + s_end[base_codes[seq_len - 2]]*U_11_RL[1];
        // NOTE:  Q_tot is only calculated one direction

        // recursive loop according to Tostesen (2003)
        for (i = 2; i < seq_len; i++) {
            U_01_RL[i] = Beta*V_10_RL[0];

            /* The loops as in the recursion from the left */
            if (i > 2)
                U_01_RL[i] += loop_ratio*(U_01_RL[i - 1] - U_01_RL[i]);
            /* V_10_RL[i - 1] is from step i - 2: apply the rescaling of
               step i - 1. DECIPHER takes that of the current step. */
            missing_rescales = rescales[seq_len - i + 1] - rescales[seq_len - i];
            switch (missing_rescales) {
                case 0:
                    U_01_RL[i] += V_10_RL[i - 1]*sigma*loop_length_factor;
                    break;
                case 1:
                    U_01_RL[i] += V_10_RL[i - 1]*rescale_factor*sigma*loop_length_factor;
                    break;
                default:
                    U_01_RL[i] += V_10_RL[i - 1]*pow(rescale_factor, missing_rescales)*sigma*loop_length_factor;
                    break;
            }

            U_11_RL[i] = s_11[base_codes[seq_len - i - 1]][base_codes[seq_len - i]]*(U_01_RL[i - 1]*s_end[base_codes[seq_len - i]] + U_11_RL[i - 1]);
            V_10_RL[i + 1] = s_010[base_codes[seq_len - i - 1]]*U_01_RL[i] + s_end[base_codes[seq_len - i - 1]]*U_11_RL[i];

            /* Rescale at the same pairs as the recursion from the left. Then
               the factors of the two values of a pair multiply to that of
               Q_tot and cancel in p(i). */
            if (rescales[seq_len - i - 1]!=rescales[seq_len - i]) {
                V_10_RL[i + 1] *= rescale_factor;
                U_01_RL[i] *= rescale_factor;
                U_11_RL[i] *= rescale_factor;
                V_10_RL[0] *= rescale_factor;
            }
        }

        /* p(i), the probability that pair i is closed (Tostesen 2003, Eq.
           11): the weight of all conformations with i closed, divided by that
           of all. The four terms: i is a helix of its own, the first pair of
           a helix, the last one, or inside. Beta is in the values from both
           sides, so it is divided out once. */
        if (output_format==0) {
            for (i = 1; i < seq_len - 1; i++) {
                *(curve + temp_index + i*amp_res.num_temps) = (U_01_LR[i]*s_010[base_codes[i]]*U_01_RL[seq_len - i - 1] + U_01_LR[i]*s_end[base_codes[i]]*U_11_RL[seq_len - i - 1] + U_11_LR[i]*s_end[base_codes[i]]*U_01_RL[seq_len - i - 1] + U_11_LR[i]*U_11_RL[seq_len - i - 1])/(Beta*Q_tot);

                // only rounding could make p(i) slightly > 1
                if (*(curve + temp_index + i*amp_res.num_temps) > 1)
                    *(curve + temp_index + i*amp_res.num_temps) = 1;
            }

            *(curve + temp_index) = V_10_RL[seq_len]/Q_tot;
            if (*(curve + temp_index) > 1)
                *(curve + temp_index) = 1;
            *(curve + temp_index + (seq_len - 1)*amp_res.num_temps) = V_10_LR[seq_len]/Q_tot;
            if (*(curve + temp_index + (seq_len - 1)*amp_res.num_temps) > 1)
                *(curve + temp_index + (seq_len - 1)*amp_res.num_temps) = 1;
            temp_index++;
        } else {
            for (i = 1; i < seq_len - 1; i++) {
                p_closed = (U_01_LR[i]*s_010[base_codes[i]]*U_01_RL[seq_len - i - 1] + U_01_LR[i]*s_end[base_codes[i]]*U_11_RL[seq_len - i - 1] + U_11_LR[i]*s_end[base_codes[i]]*U_01_RL[seq_len - i - 1] + U_11_LR[i]*U_11_RL[seq_len - i - 1])/(Beta*Q_tot);

                // only rounding could make p(i) slightly > 1
                if (p_closed > 1) {
                    *(curve + temp_index) += 1;
                } else {
                    *(curve + temp_index) += p_closed;
                }
            }

            p_closed = V_10_RL[seq_len]/Q_tot;
            if (p_closed > 1) {
                *(curve + temp_index) += 1;
            } else {
                *(curve + temp_index) += p_closed;
            }
            p_closed = V_10_LR[seq_len]/Q_tot;
            if (p_closed > 1) {
                *(curve + temp_index) += 1;
            } else {
                *(curve + temp_index) += p_closed;
            }

            *(curve + temp_index) /= seq_len; // average helicity

            if (temp_phase > 2) {
                // calculate slope
                slope = (*(curve + temp_index_stack[0]) - *(curve + temp_index_stack[temp_index_stack_top]))/(temps[temp_index_stack[0]] - temps[temp_index_stack[temp_index_stack_top]]);

                if (-1*slope < 1e-3) { // linearly interpolate points
                    for (i = temp_index_stack[0] + 1; i < temp_index_stack[temp_index_stack_top]; i++)
                        *(curve + i) = slope*(temps[i] - temps[temp_index_stack[0]]) + *(curve + temp_index_stack[0]);
                    temp_index_stack[0] = temp_index_stack[temp_index_stack_top];

                    temp_index_stack[0] = temp_index_stack[temp_index_stack_top];
                    while ((temp_index_stack[temp_index_stack_top - 1] + 1L)==temp_index_stack[temp_index_stack_top]) {
                        temp_index_stack[0] = temp_index_stack[temp_index_stack_top - 1];
                        temp_index_stack_top--;
                    }
                } else {
                    temp_index_stack_top++; // iterate
                }
            }
        }

    }

    if (output_format!=0) {
        /* deriv, the negative slope of the curve. A natural cubic spline runs
           through the points temp_index - 1, temp_index and temp_index + 1; the
           a_.. and b_.. are the equations for its slopes, spline_slope is the
           slope at point temp_index. */
        double a_11, a_12, a_22, a_23, a_33;
        double b_1, b_2, b_3;
        double spline_slope, prev_spline_slope = 0.0;
        for (temp_index = 1; temp_index < amp_res.num_temps - 1; temp_index++) {
            a_12 = 1/(temps[temp_index] - temps[temp_index - 1]);
            a_11 = 2*a_12;
            a_23 = 1/(temps[temp_index + 1] - temps[temp_index]);
            a_22 = 2*(a_12 + a_23);
            a_33 = 2*a_23;
            b_1 = 3*(*(curve + temp_index) - *(curve + temp_index - 1))/((temps[temp_index] - temps[temp_index - 1])*(temps[temp_index] - temps[temp_index - 1]));
            b_3 = 3*(*(curve + temp_index + 1) - *(curve + temp_index))/((temps[temp_index + 1] - temps[temp_index])*(temps[temp_index + 1] - temps[temp_index]));
            b_2 = b_1 + b_3;

            spline_slope = (a_33*(a_11*b_2 - a_12*b_1) - b_3*a_23*a_11)/(a_33*(a_11*a_22 - a_12*a_12) - a_23*a_11*a_23);
            if (temp_index==1) {
                *(amp_res.deriv + temp_index - 1) = -1*(b_1 - a_12*spline_slope)/a_11; // at the first point
            } else {
                *(amp_res.deriv + temp_index - 1) = -1*prev_spline_slope; // previous -spline_slope
            }
            if (temp_index==(amp_res.num_temps - 2)) {
                *(amp_res.deriv + temp_index) = -1*spline_slope; // current -spline_slope
                *(amp_res.deriv + temp_index + 1) = -1*(b_3 - a_23*spline_slope)/a_33; // at the last point
                if (*(amp_res.deriv + temp_index + 1) < 0) // sometimes the slope is positive
                    *(amp_res.deriv + temp_index + 1) = 0;
            }
            prev_spline_slope = spline_slope;
        }

        /* The melting points: peaks of deriv that rise more than 0.001 above
           the last minimum on their hot side (deriv_last_minimum). The scan
           starts at the highest temperature, so the first peak has to rise
           above the derivative at that end, and melt_points[0] is the highest
           melting point; ampliconfindsalt() relies on this order. */
        deriv_last_minimum = *(amp_res.deriv + amp_res.num_temps - 1);
        for (temp_index = amp_res.num_temps - 2; temp_index > 0; temp_index--) {
            if ((*(amp_res.deriv + temp_index) - *(amp_res.deriv + temp_index - 1) < 0.0000000001) &&
                (*(amp_res.deriv + temp_index) - *(amp_res.deriv + temp_index + 1) < 0.0000000001)) {
                deriv_last_minimum = *(amp_res.deriv + temp_index);
            }
            if ((*(amp_res.deriv + temp_index) - *(amp_res.deriv + temp_index - 1) > 0.0000000001) &&
                (*(amp_res.deriv + temp_index) - *(amp_res.deriv + temp_index + 1) > 0.0000000001) &&
                (*(amp_res.deriv + temp_index) - deriv_last_minimum > 0.001)) {
                if (amp_res.num_melt_points < 10) {
                    amp_res.melt_points[amp_res.num_melt_points] = *(temps + temp_index);
                    amp_res.num_melt_points++;
                }
            }
        }
        /* No peak in the calculated range (60 - 100 C) */
        if (amp_res.num_melt_points == 0) {
            amp_res.amp_error = 3;
        }
    }

    amp_free_memory_blocks(memory_blocks, num_memory_blocks);

    return amp_res;
}

amplicon_result ampliconfindsalt(const  char *given_seq,
                                 double wanted_tm,
                                 double dmso_conc,
                                 double dmso_fact,
                                 double formamide_conc,
                                 amp_tm_parameters_type tm_method,
                                 amp_salt_correction_type salt_corrections,
                                 amp_tm_formula_type tm_formula,
                                 int output_format) {
    int num_tries = 0;
    int cont = 1;
    double salt_conc = 10.0;
    double salt_min_conc = 10.0;
    double salt_max_conc = 10.0;
    double salt_step = 10.0;
    double melt_point;
    double salt_lower_conc = 10.0;  /* the last one with a lower melting point */
    double lower_melt_point = 0.0;  /* its melting point, 0.0 if below 60 C */
    int salt_found = 0;
    amplicon_result amp_res;

    wanted_tm = ((int) (wanted_tm * 10.0 + 0.5)) / 10.0;

    /* Up to 1 M in steps of 10 mM, then at most 10 steps of 1 mM */
    while ((cont == 1) && (salt_conc < 1000.5) && (num_tries < 200)) {
        num_tries++;
        amp_res = amplicontm(given_seq, salt_conc, 0.0, 0.0, dmso_conc, dmso_fact, formamide_conc,
                         tm_method, salt_corrections, tm_formula, 1);
        melt_point = amp_res.melt_points[0];
        if (amp_res.amp_error == 3 && wanted_tm >= 60.0) {
            /* No melting point from 60 to 100 C */
            melt_point = 0.0;
        } else if (amp_res.amp_error > 0) {
            free_amplicon_result(&amp_res);
            return amp_res;
        }
        /* The melting points rise with the salt, by less than 20 C for
           ten times as much. The curve ends at 100 C: when the highest
           one passes it, a lower one or none is found. */
        if (melt_point < lower_melt_point
            && lower_melt_point + 20.0 * log10(salt_conc / salt_lower_conc) > 99.0) {
            melt_point = 200.0;
        }

        if (fabs(melt_point - wanted_tm) < 0.01) {
            salt_found = 1;
            free_amplicon_result(&amp_res);
            break;
        }

        /* The search starts at the lowest allowed concentration; if the
           melting temperature is already too high there, no salt
           concentration reaches wanted_tm */
        if (salt_conc < 10.0 + 0.5 && melt_point > wanted_tm) {
            amp_res.amp_error = 10;
            free_amplicon_result(&amp_res);
            return amp_res;
        }

        if (melt_point < wanted_tm) {
            salt_lower_conc = salt_conc;
            lower_melt_point = melt_point;
            salt_conc += salt_step;
        } else {
            salt_conc -= salt_step;
            salt_step /= 10.0;
            if (salt_step < 0.5) {
                salt_found = 1;
                if (lower_melt_point == 0.0) {
                    salt_conc += 1.0;  /* below 60 C there is no melting point */
                }
                free_amplicon_result(&amp_res);
                break;
            }
        }
        free_amplicon_result(&amp_res);
    }
    /* At 1 M the melting temperature is still below wanted_tm */
    if (salt_found == 0) {
        amp_res.amp_error = 11;
        return amp_res;
    }
    salt_min_conc = salt_conc;
    while (salt_min_conc > 10) {
        salt_min_conc -= 1.0;
        amp_res = amplicontm(given_seq, salt_min_conc, 0.0, 0.0, dmso_conc, dmso_fact, formamide_conc,
                         tm_method, salt_corrections, tm_formula, 1);
        if (amp_res.amp_error == 3) {
            /* No melting point any more: the plateau ends here */
            salt_min_conc += 1.0;
            free_amplicon_result(&amp_res);
            break;
        }
        if (amp_res.amp_error > 0) {
            free_amplicon_result(&amp_res);
            return amp_res;
        }
        if (amp_res.num_melt_points == 0) {
            /* No melting point any more: the plateau ends here */
            salt_min_conc += 1.0;
            free_amplicon_result(&amp_res);
            break;
        }

        if (fabs(amp_res.melt_points[0] - wanted_tm) > 0.01) {
            salt_min_conc += 1.0;
            free_amplicon_result(&amp_res);
            break;
        }
        free_amplicon_result(&amp_res);
    }
    salt_max_conc = salt_conc;
    while (salt_max_conc < 1000) {
        salt_max_conc += 1.0;
        amp_res = amplicontm(given_seq, salt_max_conc, 0.0, 0.0, dmso_conc, dmso_fact, formamide_conc,
                         tm_method, salt_corrections, tm_formula, 1);
        if (amp_res.amp_error == 3) {
            /* No melting point any more: the plateau ends here */
            salt_max_conc -= 1.0;
            free_amplicon_result(&amp_res);
            break;
        }
        if (amp_res.amp_error > 0) {
            free_amplicon_result(&amp_res);
            return amp_res;
        }
        if (amp_res.num_melt_points == 0) {
            /* No melting point any more: the plateau ends here */
            salt_max_conc -= 1.0;
            free_amplicon_result(&amp_res);
            break;
        }

        if (fabs(amp_res.melt_points[0] - wanted_tm) > 0.01) {
            salt_max_conc -= 1.0;
            free_amplicon_result(&amp_res);
            break;
        }
        free_amplicon_result(&amp_res);
    }
    salt_conc = (salt_max_conc + salt_min_conc) / 2.0;
    return amplicontm(given_seq, salt_conc, 0.0, 0.0, dmso_conc, dmso_fact, formamide_conc,
                      tm_method, salt_corrections, tm_formula, output_format);
}
