/*
 * c_link_example.c — C bench program linking the C ABI of the solver.
 * Build with:
 *
 *   gcc -std=c11 -Iinclude examples/c_link_example.c \
 *       build/libthermal_batch.a -lpthread -o c_link_example
 */
#include "thermal_batch/thermal_batch_c.h"

#include <stdio.h>

int main(void) {
    tb_input inputs[2] = {
        {0.10, 0.03, 0.009, -1.0, 0, 0},
        {0.01, 0.003, 0.002, -1.0, 0, 0},
    };

    tb_batch* batch = NULL;
    int rc = tb_batch_create(inputs, 2, &batch);
    if (rc != TB_OK) {
        fprintf(stderr, "tb_batch_create failed: %d\n", rc);
        return 1;
    }

    for (int i = 0; i < tb_batch_group_count(batch); ++i) {
        if (tb_batch_group_status(batch, i) != TB_OK) {
            printf("group %d failed: %s\n", i,
                   tb_batch_group_error(batch, i));
            continue;
        }
        printf("group %d: max_rise=%.10g at sample %d; segments:\n", i,
               tb_batch_max_rise(batch, i), tb_batch_max_index(batch, i));
        int n = tb_batch_segment_count(batch, i);
        for (int j = 0; j < n; ++j) {
            int s = 0, e = 0;
            tb_batch_segment(batch, i, j, &s, &e);
            printf("   [%d, %d]\n", s, e);
        }
    }
    printf("batch CPU time: %.6f s; library %s\n",
           tb_batch_cpu_seconds(batch), tb_version());

    tb_batch_destroy(batch);
    return 0;
}
