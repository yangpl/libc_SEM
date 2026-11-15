#ifndef SEM_ENGINE_H
#define SEM_ENGINE_H
#include "shot.h"
typedef struct {
  shot_t shot;
  int *rec_node;
  float *rec_weight;
  float **work, **work_b;
  float **dobs_z, **dobs_x;
  int n, p, nr;
} engine_t;
void engine_init(engine_t *, acq_t *, sim_t *);
void engine_close(engine_t *);
double engine_objective(engine_t *, acq_t *, sim_t *, int, float *, float *);
void engine_step(engine_t *, sim_t *, int);
#endif
