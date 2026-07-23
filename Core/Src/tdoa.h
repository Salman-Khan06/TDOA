/*
 * tdoa.h
 *
 *  Created on: Jul 23, 2026
 *      Author:
 */

/* =====================================================================
 * tdoa_tracker.h
 * 4-Microphone TDOA Multilateration for STM32F401
 * ===================================================================== */

#ifndef TDOA_TRACKER_H
#define TDOA_TRACKER_H

#include <stdint.h>
#include <stdbool.h>

// A simple structure to hold 3D spatial coordinates (X, Y, Z)
typedef struct {
    float x;
    float y;
    float z;
} Coordinate3D_t;

/*
 * Prime the tracker with an expected starting area. Call this before
 * the first real tracking loop so the math doesn't accidentally
 * lock onto the mathematical ghost coordinate on its very first reading.
 */
void TDOA_SeedInitialPosition(Coordinate3D_t roughEstimate);

/*
 * calculates the time differences, feed the time delays (in seconds) here.
 * Returns true if a valid target location in the sky is found.
 */
bool TDOA_GetExactLocation(float timeDelay21, float timeDelay31, float timeDelay41, Coordinate3D_t *finalResult);

/*
 * Resets the tracking history. Call this if the interceptor target is lost,
 * destroyed, or a new track needs to be established.
 */
void TDOA_ResetTrackingHistory(void);

#endif

/* TDOA_TRACKER_H */ /* SRC_TDOA_H_ */
