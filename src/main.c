/**
 * @file main.c
 * @brief Main entry point for the mandelbrot application.
 * @author K. Desnos
 * @date 2026.09.15
 */

#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

#include "md5.h"
#include "clock.h"
#include "yuvDisplay.h"
#include "mandelbrot.h"

#define MAX_ITER 75

int stopThreads = 0;

int main(int argc, char *argv[])
{
    printf("OpenMP max threads: %d\n", omp_get_max_threads());

    yuvDisplayInit(0, DISPLAY_W, DISPLAY_H);

    double       cumulativeTime  = 0.0;
    unsigned int cumulativeSteps = 0;

    unsigned int originIndex      = 0;
    unsigned int destinationIndex = 1;

    while (!stopThreads)
    {
        TrajectoryPoint *origin      = &trajectory[originIndex];
        TrajectoryPoint *destination = &trajectory[destinationIndex];

        startTiming(0);

        unsigned int step;
        for (step = 0; step < destination->steps && !stopThreads; step++)
        {
            double ratio = (double)step / (double)destination->steps;

            MandelbrotComplex center = {
                (destination->center.real - origin->center.real) * ratio + origin->center.real,
                (destination->center.imag - origin->center.imag) * ratio + origin->center.imag
            };
            double delta = (destination->length - origin->length) * ratio + origin->length;
            double xMin  = center.real - delta / 2.0;
            double xMax  = center.real + delta / 2.0;
            double yMin  = center.imag - delta / 2.0;
            double yMax  = center.imag + delta / 2.0;

            /* Step 1 — compute Mandelbrot (all threads used here) */
            unsigned int *mandelbrot_set = fillMandelbrot(DISPLAY_H, DISPLAY_W,
                                                          xMin, xMax, yMin, yMax,
                                                          MAX_ITER);
            /* Step 2 — checksum */
            MD5_Update(DISPLAY_H * DISPLAY_W * sizeof(unsigned int), mandelbrot_set);

            /* Step 3 — convert to YUV (all threads used here) */
            unsigned char *yuv_image = mandelbrotToYUV(mandelbrot_set,
                                                       DISPLAY_H, DISPLAY_W,
                                                       MAX_ITER);
            free(mandelbrot_set);

            /* Step 4 — display (single-threaded SDL, cannot be parallelised) */
            yuvDisplay(0,
                       yuv_image,
                       yuv_image + DISPLAY_H * DISPLAY_W,
                       yuv_image + (unsigned int)(1.5 * DISPLAY_H * DISPLAY_W));
            free(yuv_image);
        }

        unsigned int time    = stopTiming(0);
        double elapsedSeconds = time / 1000000.0;
        cumulativeTime       += elapsedSeconds;
        cumulativeSteps      += step;
        double fps            = step / elapsedSeconds;
        double cumulativeFps  = cumulativeSteps / cumulativeTime;
        printf("FPS: %.2f (global: %.2f)\n", fps, cumulativeFps);

        originIndex      = (originIndex + 1)     % trajectoryLength;
        destinationIndex = (destinationIndex + 1) % trajectoryLength;
    }

    
    yuvFinalize(0);
    return 0;
}
