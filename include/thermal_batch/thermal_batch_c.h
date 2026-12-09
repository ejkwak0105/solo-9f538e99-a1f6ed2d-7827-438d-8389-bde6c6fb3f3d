/*
 * thermal_batch_c.h — C link surface for the thermal-strip batch solver.
 *
 * Minimal example:
 *
 *   #include <thermal_batch/thermal_batch_c.h>
 *   tb_input in[1] = {{0.1, 0.03, 0.009, -1.0, 0, 0}};
 *   tb_batch* b = NULL;
 *   if (tb_batch_create(in, 1, &b) != TB_OK) { ... }
 *   double peak = tb_batch_max_rise(b, 0);
 *   int nseg = tb_batch_segment_count(b, 0);
 *   for (int j = 0; j < nseg; ++j) {
 *       int s, e;
 *       tb_batch_segment(b, 0, j, &s, &e);   // inclusive sample indices
 *   }
 *   tb_batch_destroy(b);
 *
 * Link with -lthermal_batch (or the static archive).  All indices are
 * inclusive sample indices on the 2000-phase grid (phase = index / 2000).
 */
#ifndef THERMAL_BATCH_C_H
#define THERMAL_BATCH_C_H

#ifdef __cplusplus
extern "C" {
#endif

#define TB_MAX_GROUPS 32
#define TB_PHASE_COUNT 2000

enum tb_status {
    TB_OK = 0,            /* call succeeded (per-group status still checked) */
    TB_ERR_ARGUMENT = 1,  /* NULL pointer or group count out of range */
    TB_ERR_TOO_MANY = 2,  /* more than TB_MAX_GROUPS groups */
    TB_ERR_INTERNAL = 3   /* allocation or solver failure */
};

/* Input for one group.  Fields mirror thermalbatch::GroupRequest. */
typedef struct tb_input {
    double period;     /* period P, bench range [0.01, 1.0] */
    double on_time;    /* power-on duration w, 0 < w < period */
    double limit;      /* forbidden temperature-rise upper limit, > 0 */
    double probe_x;    /* probe x in (0,1); value <= 0 selects 0.25 */
    int phase_count;   /* 0 selects TB_PHASE_COUNT (2000) */
    int mode_count;    /* 0 selects the automatic mode count */
} tb_input;

/* Opaque batch result handle. */
typedef struct tb_batch tb_batch;

/* Solve n groups (1 <= n <= TB_MAX_GROUPS).  On success *out is a valid
 * handle that must be released with tb_batch_destroy.  Returns TB_OK at
 * call level; inspect tb_batch_group_status() for each group. */
int tb_batch_create(const tb_input* inputs, int n, tb_batch** out);

/* Release a handle (NULL is tolerated). */
void tb_batch_destroy(tb_batch* batch);

/* Number of groups in the handle. */
int tb_batch_group_count(const tb_batch* batch);

/* Per-group status: TB_OK when solved, otherwise TB_ERR_*. */
int tb_batch_group_status(const tb_batch* batch, int group);

/* Per-group error message (valid while the handle lives; NULL if ok). */
const char* tb_batch_group_error(const tb_batch* batch, int group);

/* Highest sampled rise at the probe and its sample index. */
double tb_batch_max_rise(const tb_batch* batch, int group);
int tb_batch_max_index(const tb_batch* batch, int group);

/* Number of forbidden segments (cross-boundary intervals already split). */
int tb_batch_segment_count(const tb_batch* batch, int group);

/* Fetch segment j as inclusive [start_index, end_index].  Returns TB_OK. */
int tb_batch_segment(const tb_batch* batch, int group, int segment,
                     int* start_index, int* end_index);

/* Total solver-core CPU time for the batch in seconds. */
double tb_batch_cpu_seconds(const tb_batch* batch);

/* Library version string. */
const char* tb_version(void);

#ifdef __cplusplus
}
#endif

#endif  /* THERMAL_BATCH_C_H */
