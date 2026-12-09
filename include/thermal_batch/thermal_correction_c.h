/*
 * thermal_correction_c.h — C link surface for the thermal-expansion
 * correction API.
 *
 * Minimal example (canonical task case: P=0.1, w=0.03, one full-strip gauge
 * with 2000 zero readings, no temperature records -> PP range
 * 0.00361490 .. 0.00542235):
 *
 *   double zeros[TB_CORR_PHASE_COUNT] = {0};
 *   tb_corr_segment seg = {0.0, 1.0, zeros, TB_CORR_PHASE_COUNT};
 *   tb_corr_request req = {0.1, 0.03, 0, 0, &seg, 1, NULL, 0};
 *   tb_correction* h = NULL;
 *   if (tb_correction_solve(&req, &h) == TB_CORR_OK) {
 *       double pmin, pmax, smin, smax;
 *       tb_correction_segment(h, 0, &pmin, &pmax, &smin, &smax);
 *       // pmin ~= 0.0036149021, pmax ~= 0.0054223532
 *       tb_correction_destroy(h);
 *   }
 *
 * Link with -lthermal_batch (or the static archive; with the static archive
 * add -lstdc++ -lm -lpthread).  All phase indices are inclusive sample
 * indices on the 2000-phase grid (phase = index / 2000).
 */
#ifndef THERMAL_BATCH_THERMAL_CORRECTION_C_H
#define THERMAL_BATCH_THERMAL_CORRECTION_C_H

#ifdef __cplusplus
extern "C" {
#endif

#define TB_CORR_MAX_SEGMENTS 32
#define TB_CORR_MAX_RECORDS 32
#define TB_CORR_PHASE_COUNT 2000

enum tb_corr_status {
    TB_CORR_OK = 0,        /* solved (check tb_correction_status for contradiction) */
    TB_CORR_INVALID = 1,   /* NULL pointer or malformed request */
    TB_CORR_CONFLICT = 2,  /* no strength satisfies all temperature records */
    TB_CORR_INTERNAL = 3   /* allocation or solver failure */
};

/* One gauge segment: endpoint normalized positions and the 2000 readings. */
typedef struct tb_corr_segment {
    double x0;                 /* endpoint position in [0,1] */
    double x1;                 /* endpoint position in [0,1] */
    const double* readings;    /* reading_count doubles */
    int reading_count;         /* must be TB_CORR_PHASE_COUNT (or phase_count) */
} tb_corr_segment;

/* One quarter-point temperature record: phase index + closed rise interval. */
typedef struct tb_corr_record {
    int phase_index;           /* 0 .. phase_count-1 */
    double rise_low;           /* closed interval lower bound */
    double rise_high;          /* closed interval upper bound */
} tb_corr_record;

/* Correction request for one specimen round.  Zero phase_count/mode_count
 * select the library defaults (2000 phases / automatic modes). */
typedef struct tb_corr_request {
    double period;                  /* P, any finite positive value */
    double on_time;                 /* w, 0 < w < period */
    int phase_count;                /* 0 selects 2000 */
    int mode_count;                 /* 0 selects automatic count */
    const tb_corr_segment* segments;
    int segment_count;              /* 1 .. TB_CORR_MAX_SEGMENTS */
    const tb_corr_record* records;  /* may be NULL when record_count == 0 */
    int record_count;               /* 0 .. TB_CORR_MAX_RECORDS */
} tb_corr_request;

/* Opaque correction result handle. */
typedef struct tb_correction tb_correction;

/* Solve one correction request.  Returns TB_CORR_OK at call level; inspect
 * tb_correction_status() for TB_CORR_CONFLICT (temperature contradiction) or
 * TB_CORR_INVALID (bad request, see tb_correction_error).  On success *out is
 * a handle released with tb_correction_destroy(). */
int tb_correction_solve(const tb_corr_request* req, tb_correction** out);

/* Release a handle (NULL is tolerated). */
void tb_correction_destroy(tb_correction* handle);

/* Overall outcome: TB_CORR_OK, TB_CORR_CONFLICT or TB_CORR_INVALID. */
int tb_correction_status(const tb_correction* handle);

/* Human-readable error/description (valid while the handle lives; may be
 * NULL on success). */
const char* tb_correction_error(const tb_correction* handle);

/* Feasible shared-strength interval after intersecting the temperature
 * records with [0.8, 1.2].  Returns 0 when no feasible strength exists. */
double tb_correction_strength_min(const tb_correction* handle);
double tb_correction_strength_max(const tb_correction* handle);
int tb_correction_has_feasible_strength(const tb_correction* handle);

/* Number of segment results (0 for a contradiction/invalid handle). */
int tb_correction_segment_count(const tb_correction* handle);

/* Fetch the per-segment attainable mechanical peak-to-peak range and the
 * strengths attaining its endpoints.  Any output pointer may be NULL.
 * Returns TB_CORR_OK on success, TB_CORR_INVALID on bad arguments/index. */
int tb_correction_segment(const tb_correction* handle, int segment,
                          double* pp_min, double* pp_max,
                          double* strength_at_min, double* strength_at_max);

/* Solver-core CPU time for the request in seconds. */
double tb_correction_cpu_seconds(const tb_correction* handle);

/* Library version string. */
const char* tb_correction_version(void);

#ifdef __cplusplus
}
#endif

#endif  /* THERMAL_BATCH_THERMAL_CORRECTION_C_H */
