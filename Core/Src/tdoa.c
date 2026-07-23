/*
 * tdoa.c
 *
 *  Created on: Jul 23, 2026
 *      Author:
 */


/* =====================================================================
 * tdoa_tracker.c
 *
 * Hardware FPU-optimized TDOA solver. Processes subgroups from the
 * 8-microphone circular array to pinpoint low-frequency propeller harmonics.
 * ===================================================================== */

#include "tdoa.h"
#include <math.h>

/* --- System Configuration --- */
#define SPEED_OF_SOUND_MPS       343.0f   // Speed of sound in meters per second

// Physical locations of a 4-mic subset from the circular array, in meters.
// Mic 0 is the reference point.
static const Coordinate3D_t MIC_POSITIONS[4] = {
    { 1.0f,  0.0f,  0.0f }, // Mic 1 (Reference)
    { 0.0f,  1.0f,  0.0f }, // Mic 2
    {-1.0f,  0.0f,  0.0f }, // Mic 3
    { 0.0f,  0.0f,  1.0f }, // Mic 4
};

// Filtering thresholds to reject mathematical glitches or impossible locations
#define MIN_PLAUSIBLE_RANGE      0.05f  // Reject false positives inside the array bounds
#define MAX_PLAUSIBLE_RANGE      50.0f  // Max tracking range
#define MIN_PLAUSIBLE_ALTITUDE   0.0f   // Target must be in the sky (Z >= 0)

/* --- Internal Structures --- */
typedef struct {
    Coordinate3D_t position;
    float          distanceFromReference;
    bool           isRangeValid;
    bool           isAltitudeValid;
} TargetCandidate_t;

static bool           hasPreviousPosition = false;
static Coordinate3D_t lastKnownPosition;

/* ---------------------------------------------------------------------
 * LINEAR ALGEBRA HELPERS (Cramer's Rule)
 * --------------------------------------------------------------------- */

static float CalculateDeterminant(const float matrix[3][3]) {
    return matrix[0][0]*(matrix[1][1]*matrix[2][2] - matrix[1][2]*matrix[2][1])
         - matrix[0][1]*(matrix[1][0]*matrix[2][2] - matrix[1][2]*matrix[2][0])
         + matrix[0][2]*(matrix[1][0]*matrix[2][1] - matrix[1][1]*matrix[2][0]);
}

static bool SolveMatrixCramer(const float matrixA[3][3], const float vectorB[3], float solution[3]) {
    float detA = CalculateDeterminant(matrixA);

    if (fabsf(detA) < 1e-9f) return false;

    for (int col = 0; col < 3; col++) {
        float tempMatrix[3][3];
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                tempMatrix[r][c] = (c == col) ? vectorB[r] : matrixA[r][c];
            }
        }
        solution[col] = CalculateDeterminant(tempMatrix) / detA;
    }
    return true;
}

static float GetMicDistanceSquared(const Coordinate3D_t *mic) {
    return (mic->x * mic->x) + (mic->y * mic->y) + (mic->z * mic->z);
}

/* ---------------------------------------------------------------------
 * CORE SOLVER: HYPERBOLOID INTERSECTION
 * --------------------------------------------------------------------- */

static int CalculatePossibleLocations(float timeDelay21, float timeDelay31, float timeDelay41, TargetCandidate_t outputCandidates[2]) {
    const Coordinate3D_t *RefMic = &MIC_POSITIONS[0];

    float distDiff[4] = {
        0.0f,
        SPEED_OF_SOUND_MPS * timeDelay21,
        SPEED_OF_SOUND_MPS * timeDelay31,
        SPEED_OF_SOUND_MPS * timeDelay41
    };

    float micDistSquared[4];
    for (int i = 0; i < 4; i++) {
        micDistSquared[i] = GetMicDistanceSquared(&MIC_POSITIONS[i]);
    }

    float matrixA[3][3], vectorB[3], vectorR1[3];
    for (int row = 0; row < 3; row++) {
        int i = row + 1;
        const Coordinate3D_t *CurrentMic = &MIC_POSITIONS[i];

        matrixA[row][0] = 2.0f * (CurrentMic->x - RefMic->x);
        matrixA[row][1] = 2.0f * (CurrentMic->y - RefMic->y);
        matrixA[row][2] = 2.0f * (CurrentMic->z - RefMic->z);

        vectorR1[row] = 2.0f * distDiff[i];
        vectorB[row]  = micDistSquared[i] - micDistSquared[0] - (distDiff[i] * distDiff[i]);
    }

    float constantPart[3], coefficientRaw[3];
    if (!SolveMatrixCramer(matrixA, vectorB, constantPart)) return 0;
    if (!SolveMatrixCramer(matrixA, vectorR1, coefficientRaw)) return 0;

    float coefficient[3] = { -coefficientRaw[0], -coefficientRaw[1], -coefficientRaw[2] };

    float Ax = constantPart[0] - RefMic->x, Bx = coefficient[0];
    float Ay = constantPart[1] - RefMic->y, By = coefficient[1];
    float Az = constantPart[2] - RefMic->z, Bz = coefficient[2];

    float quadA = (Bx * Bx) + (By * By) + (Bz * Bz) - 1.0f;
    float quadB = 2.0f * ((Ax * Bx) + (Ay * By) + (Az * Bz));
    float quadC = (Ax * Ax) + (Ay * Ay) + (Az * Az);

    if (fabsf(quadA) < 1e-9f) return 0;

    float discriminant = (quadB * quadB) - (4.0f * quadA * quadC);
    if (discriminant < 0.0f) return 0;

    // Calculate the True Point and the Ghost Point
    float sqrtDisc = sqrtf(discriminant);
    float roots[2] = { (-quadB + sqrtDisc) / (2.0f * quadA), (-quadB - sqrtDisc) / (2.0f * quadA) };

    for (int k = 0; k < 2; k++) {
        float R1 = roots[k];
        outputCandidates[k].distanceFromReference = R1;
        outputCandidates[k].position.x = constantPart[0] + coefficient[0] * R1;
        outputCandidates[k].position.y = constantPart[1] + coefficient[1] * R1;
        outputCandidates[k].position.z = constantPart[2] + coefficient[2] * R1;

        outputCandidates[k].isRangeValid    = (R1 >= MIN_PLAUSIBLE_RANGE && R1 <= MAX_PLAUSIBLE_RANGE);
        outputCandidates[k].isAltitudeValid = (outputCandidates[k].position.z >= MIN_PLAUSIBLE_ALTITUDE);
    }
    return 2;
}

/* ---------------------------------------------------------------------
 * PUBLIC API
 * --------------------------------------------------------------------- */

void TDOA_SeedInitialPosition(Coordinate3D_t roughEstimate) {
    lastKnownPosition = roughEstimate;
    hasPreviousPosition = true;
}

void TDOA_ResetTrackingHistory(void) {
    hasPreviousPosition = false;
}

bool TDOA_GetExactLocation(float timeDelay21, float timeDelay31, float timeDelay41, Coordinate3D_t *finalResult) {
    TargetCandidate_t candidates[2];

    int foundPoints = CalculatePossibleLocations(timeDelay21, timeDelay31, timeDelay41, candidates);
    if (foundPoints == 0) return false;

    bool isCand0Valid = candidates[0].isRangeValid && candidates[0].isAltitudeValid;
    bool isCand1Valid = candidates[1].isRangeValid && candidates[1].isAltitudeValid;

    int chosenIndex = -1;

    // Filter out the ghost coordinate
    if (isCand0Valid && !isCand1Valid) {
        chosenIndex = 0;
    } else if (isCand1Valid && !isCand0Valid) {
        chosenIndex = 1;
    } else if (isCand0Valid && isCand1Valid) {
        if (!hasPreviousPosition) return false;

        // Pick the coordinate closest to the drone's last known trajectory
        float dist0 = (candidates[0].position.x - lastKnownPosition.x) * (candidates[0].position.x - lastKnownPosition.x)
                    + (candidates[0].position.y - lastKnownPosition.y) * (candidates[0].position.y - lastKnownPosition.y)
                    + (candidates[0].position.z - lastKnownPosition.z) * (candidates[0].position.z - lastKnownPosition.z);

        float dist1 = (candidates[1].position.x - lastKnownPosition.x) * (candidates[1].position.x - lastKnownPosition.x)
                    + (candidates[1].position.y - lastKnownPosition.y) * (candidates[1].position.y - lastKnownPosition.y)
                    + (candidates[1].position.z - lastKnownPosition.z) * (candidates[1].position.z - lastKnownPosition.z);

        chosenIndex = (dist0 <= dist1) ? 0 : 1;
    } else {
        return false;
    }

    *finalResult = candidates[chosenIndex].position;
    lastKnownPosition = *finalResult;
    hasPreviousPosition = true;

    return true;
}
