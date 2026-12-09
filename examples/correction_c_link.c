/*
 * correction_c_link.c — C bench program linking the correction C ABI.
 *
 * Build with:
 *
 *   gcc -std=c11 -O2 -Iinclude examples/correction_c_link.c \
 *       build/libthermal_batch.a -lstdc++ -lm -lpthread -o correction_c_link
 *
 * Canonical task case: P=0.1, w=0.03, full-strip gauge with 2000 zero
 * readings and no temperature records -> PP range 0.00361490 .. 0.00542235.
 */
#include "thermal_batch/thermal_correction_c.h"

#include <math.h>
#include <stdio.h>

int main(void) {
    double zeros[TB_CORR_PHASE_COUNT];
    for (int k = 0; k < TB_CORR_PHASE_COUNT; ++k) zeros[k] = 0.0;

    tb_corr_segment seg = {0.0, 1.0, zeros, TB_CORR_PHASE_COUNT};
    tb_corr_request req = {
        0.10,             /* period */
        0.03,             /* on_time */
        0,                /* phase_count: 0 -> 2000 */
        0,                /* mode_count: 0 -> automatic */
        &seg, 1,          /* segments */
        NULL, 0           /* temperature records */
    };

    tb_correction* handle = NULL;
    int rc = tb_correction_solve(&req, &handle);
    if (rc != TB_CORR_OK || handle == NULL) {
        fprintf(stderr, "tb_correction_solve failed: %d\n", rc);
        return 1;
    }

    int status = tb_correction_status(handle);
    if (status == TB_CORR_CONFLICT) {
        printf("temperature contradiction: %s\n",
               tb_correction_error(handle));
        tb_correction_destroy(handle);
        return 2;
    }
    if (status != TB_CORR_OK) {
        printf("invalid request: %s\n", tb_correction_error(handle));
        tb_correction_destroy(handle);
        return 1;
    }

    printf("feasible S in [%.12g, %.12g]; %d segment(s); CPU %.6f s; "
           "library %s\n",
           tb_correction_strength_min(handle),
           tb_correction_strength_max(handle),
           tb_correction_segment_count(handle),
           tb_correction_cpu_seconds(handle),
           tb_correction_version());

    for (int i = 0; i < tb_correction_segment_count(handle); ++i) {
        double pmin = 0.0, pmax = 0.0, smin = 0.0, smax = 0.0;
        rc = tb_correction_segment(handle, i, &pmin, &pmax, &smin, &smax);
        if (rc != TB_CORR_OK) {
            fprintf(stderr, "segment fetch failed: %d\n", rc);
            continue;
        }
        printf("segment %d: mechanical PP min=%.12g (S=%.6g)  "
               "max=%.12g (S=%.6g)\n",
               i, pmin, smin, pmax, smax);
        printf("  errors vs task endpoints: min %.3e, max %.3e "
               "(tol 1e-7)\n",
               fabs(pmin - 0.00361490), fabs(pmax - 0.00542235));
    }

    tb_correction_destroy(handle);
    return 0;
}
