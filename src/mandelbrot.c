/**
 * @file mandelbrot.c
 * @brief Implementation of the mandelbrot application.
 * @author K. Desnos
 * @date 2026.09.15
 *
 * OpenMP optimizations applied:
 *  - mandelbrot()     : escape test uses norm² (no hypot/sqrt call in hot loop)
 *  - fillMandelbrot() : parallel for schedule(dynamic,1), pre-computed dx/dy
 *  - mandelbrotToYUV(): parallel for schedule(static)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

#include "mandelbrot.h"

static const unsigned char yuv_in_color[]  = {0,  128, 128};
static const unsigned char yuv_min_color[] = {22, 228, 111};
static const unsigned char yuv_max_color[] = {72, 84,  255};

const unsigned char *YUV_IN_COLOR  = yuv_in_color;
const unsigned char *YUV_MIN_COLOR = yuv_min_color;
const unsigned char *YUV_MAX_COLOR = yuv_max_color;

unsigned int trajectoryLength = 5;

TrajectoryPoint trajectory[] = {
    {{0.0,   0.0 }, 4.0,  100},
    {{-0.5,  0.0 }, 2.0,   50},
    {{-0.75, 0.1 }, 1.0,   50},
    {{-1.00, 0.25}, 0.5,   50},
    {{-1.00, 0.3 }, 0.25, 100}
};

unsigned int mandelbrot(MandelbrotComplex c, unsigned int max_iter)
{
    double zr = 0.0, zi = 0.0;
    double zr2, zi2;
    unsigned int iter = 0;

    while (iter < max_iter)
    {
        zr2 = zr * zr;
        zi2 = zi * zi;
        if (zr2 + zi2 > 4.0)
            break;
        zi = 2.0 * zr * zi + c.imag;
        zr = zr2 - zi2 + c.real;
        iter++;
    }

    return iter;
}

unsigned int *fillMandelbrot(unsigned int width, unsigned int height,
                             double x_min, double x_max,
                             double y_min, double y_max,
                             unsigned int max_iter)
{
    unsigned int *mandelbrot_set =
        (unsigned int *)malloc(width * height * sizeof(unsigned int));
    if (mandelbrot_set == NULL)
    {
        fprintf(stderr, "Memory allocation failed for mandelbrot_set\n");
        return NULL;
    }

    if (x_min + (x_max - x_min) / (width  - 1) == x_min ||
        y_min + (y_max - y_min) / (height - 1) == y_min)
    {
        fprintf(stderr, "Range is too small for sufficient precision\n");
        free(mandelbrot_set);
        return NULL;
    }

    double dx = (x_max - x_min) / (double)(width  - 1);
    double dy = (y_max - y_min) / (double)(height - 1);

    int j, i;
    #pragma omp parallel for schedule(dynamic, 1) private(i)
    for (j = 0; j < (int)height; j++)
    {
        for (i = 0; i < (int)width; i++)
        {
            MandelbrotComplex c = {x_min + dx * i, y_min + dy * j};
            mandelbrot_set[j * width + i] = mandelbrot(c, max_iter);
        }
    }

    return mandelbrot_set;
}

unsigned char *mandelbrotToYUV(unsigned int *mandelbrot_set,
                               unsigned int width, unsigned int height,
                               unsigned int max_iter)
{
    unsigned char *yuv_image =
        (unsigned char *)malloc(width * height * 3 * sizeof(unsigned char));
    if (yuv_image == NULL)
    {
        fprintf(stderr, "Memory allocation failed for yuv_image\n");
        return NULL;
    }

    unsigned char *y_plane = yuv_image;
    unsigned char *u_plane = yuv_image + width * height;
    unsigned char *v_plane = yuv_image + (unsigned int)(1.5 * width * height);

    int j, i;
    #pragma omp parallel for schedule(static) private(i)
    for (j = 0; j < (int)height; j += 2)
    {
        for (i = 0; i < (int)width; i += 2)
        {
            unsigned int u_val = 0;
            unsigned int v_val = 0;

            for (int jj = 0; jj < 2; jj++)
            {
                for (int ii = 0; ii < 2; ii++)
                {
                    unsigned int idx  = (j + jj) * width + (i + ii);
                    unsigned int iter = mandelbrot_set[idx];

                    if (iter >= max_iter)
                    {
                        y_plane[idx] = YUV_IN_COLOR[0];
                        u_val        += YUV_IN_COLOR[1];
                        v_val        += YUV_IN_COLOR[2];
                    }
                    else
                    {
                        double t     = sqrt((double)iter / max_iter);
                        y_plane[idx] = (unsigned char)((1.0 - t) * YUV_MIN_COLOR[0] + t * YUV_MAX_COLOR[0]);
                        u_val       += (unsigned int) ((1.0 - t) * YUV_MIN_COLOR[1] + t * YUV_MAX_COLOR[1]);
                        v_val       += (unsigned int) ((1.0 - t) * YUV_MIN_COLOR[2] + t * YUV_MAX_COLOR[2]);
                    }
                }
            }

            u_plane[(j / 2) * (width / 2) + (i / 2)] = (unsigned char)(u_val / 4);
            v_plane[(j / 2) * (width / 2) + (i / 2)] = (unsigned char)(v_val / 4);
        }
    }
    return yuv_image;

    
}
