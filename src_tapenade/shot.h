#ifndef SEM_SHOT_H
#define SEM_SHOT_H
#include "sem2d.h"
/* Fixed acquisition data, prepared once, never modified during AD replay. */
typedef struct {
  int nsrc;
  float *source_w1, *source_w2;
} shot_t;
#endif
