/**
 * @file test_escapes.c
 * Test: \n, \t, backslash \, quote "test", percent %d
 */

#include "../include/pdn_types.h"
#include <stdio.h>

/* Path: C:\test\file.txt */
int test_func(double x) {
    if (x > 1.0e-9 && x < 1.0e12) {
        printf("x = %g\n", x);
        return 1;
    }
    return 0;
}
