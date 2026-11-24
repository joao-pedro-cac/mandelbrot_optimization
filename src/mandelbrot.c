/**
 * @file mandelbrot.c
 * @brief Implementation of the mandelbrot application.
 * @author K. Desnos
 * @date 2026.09.15
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "mandelbrot.h"

static const unsigned char yuv_in_color[] = {0, 128, 128};
static const unsigned char yuv_min_color[] = {22, 228, 111};
static const unsigned char yuv_max_color[] = {72, 84, 255};

const unsigned char *YUV_IN_COLOR = yuv_in_color;
const unsigned char *YUV_MIN_COLOR = yuv_min_color;
const unsigned char *YUV_MAX_COLOR = yuv_max_color;

/**
 * @brief Length of the trajectory array.
 */
unsigned int trajectoryLength = 5;

/**
 * @brief Array of trajectory points for exploring the Mandelbrot set.
 */
TrajectoryPoint trajectory[] = {
    {{0.0, 0.0}, 4.0, 100},
    {{-0.5, 0.0}, 2.0, 50},
    {{-0.75, 0.1}, 1.0, 50},
    {{-1.00, 0.25}, 0.5, 50},
    {{-1.00, 0.3}, 0.25, 100}};

unsigned int mandelbrot(MandelbrotComplex c, unsigned int max_iter)
{
    MandelbrotComplex z = {0.0, 0.0};
    unsigned int iter = 0;

    while (hypot(z.real, z.imag) <= 2.0 && iter < max_iter)
    {
        double real = z.real * z.real - z.imag * z.imag + c.real;
        z.imag = 2.0 * z.real * z.imag + c.imag;
        z.real = real;
        iter++;
    }

    return iter;
}

unsigned int *fillMandelbrot(unsigned int width, unsigned int height, double x_min, double x_max, double y_min, double y_max, unsigned int max_iter)
{

    // Allocate memory for the Mandelbrot set array
    unsigned int *mandelbrot_set = (unsigned int *)malloc(width * height * sizeof(unsigned int));
    if (mandelbrot_set == NULL)
    {
        fprintf(stderr, "Memory allocation failed for mandelbrot_set\n");
        return NULL;
    }

    // Check that the precision of the complex number is sufficient for the given range
    if (x_min + (x_max - x_min) * 1.0 / (width - 1) == x_min || y_min + (y_max - y_min) * 1.0 / (height - 1) == y_min)
    {
        fprintf(stderr, "Range is too small for sufficient precision\n");
        free(mandelbrot_set);
        return NULL;
    }

    // Fill the Mandelbrot set array
    #pragma omp parallel for schedule(dynamic)
    for (unsigned int j = 0; j < height; j++)
    {
        for (unsigned int i = 0; i < width; i++)
        {
            double x = x_min + (x_max - x_min) * i / (width - 1);
            double y = y_min + (y_max - y_min) * j / (height - 1);
            MandelbrotComplex c = {x, y};
            mandelbrot_set[j * width + i] = mandelbrot(c, max_iter);
        }
    }

    return mandelbrot_set;
}

unsigned char *mandelbrotToYUV(unsigned int *mandelbrot_set, unsigned int width, unsigned int height, unsigned int max_iter)
{

    // Allocate memory for the YUV image
    unsigned char *yuv_image = (unsigned char *)malloc(width * height * 3 * sizeof(unsigned char));
    if (yuv_image == NULL)
    {
        fprintf(stderr, "Memory allocation failed for yuv_image\n");
        return NULL;
    }

    // Create separate pointers for Y, U, and V components
    unsigned char *y = yuv_image;
    unsigned char *u = yuv_image + width * height;
    unsigned char *v = yuv_image + (unsigned int)(1.5 * width * height);

    // Fill the YUV image based on the Mandelbrot set values
    // Scan the pixels in 2x2 blocks to compute U and V values
    for (unsigned int j = 0; j < height; j += 2)
    {
        for (unsigned int i = 0; i < width; i += 2)
        {
            unsigned int u_val = 0;
            unsigned int v_val = 0;
            // Process each pixel in the 2x2 block
            // Accumulate U and V values for the 2x2 block
            for (unsigned int jj = 0; jj < 2; jj++)
            {
                for (unsigned int ii = 0; ii < 2; ii++)
                {
                    unsigned int idx = (j + jj) * width + (i + ii);
                    unsigned int iter = mandelbrot_set[idx];
                    if (iter >= max_iter)
                    {
                        // Point is in the Mandelbrot set, use YUV_IN_COLOR
                        y[idx] = YUV_IN_COLOR[0];
                        u_val += YUV_IN_COLOR[1];
                        v_val += YUV_IN_COLOR[2];
                    }
                    else
                    {
                        // Point is not in the Mandelbrot set, interpolate between YUV_MIN_COLOR and YUV_MAX_COLOR
                        double t = sqrt((double)iter / max_iter);
                        y[idx] = (unsigned char)((1 - t) * YUV_MIN_COLOR[0] + t * YUV_MAX_COLOR[0]);
                        u_val += (unsigned char)((1 - t) * YUV_MIN_COLOR[1] + t * YUV_MAX_COLOR[1]);
                        v_val += (unsigned char)((1 - t) * YUV_MIN_COLOR[2] + t * YUV_MAX_COLOR[2]);
                    }
                }
            }

            // Average the U and V values for the 2x2 block
            u[(j / 2) * (width / 2) + (i / 2)] = u_val / 4;
            v[(j / 2) * (width / 2) + (i / 2)] = v_val / 4;
        }
    }

    return yuv_image;
}