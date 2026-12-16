/* =============================================================================
 Title: Empty R Script
 Description: Empty R Script
 Author: Pierre BADY <pierre.bady@free.fr>
 Date: {$DateTime}
 Revision: {$DateTime}
 Version: 0.1
 Comments: RAS
 License: GPL version 2 or newer
 Copyright (C) 2008  Pierre BADY

 This program is free software; you can redistribute it and/or
 modify it under the terms of the GNU General Public License
 as published by the Free Software Foundation; either version 2
 of the License, or (at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.
============================================================================= */
# include <stdio.h>
# include <stdlib.h>
# include <math.h>


void vecalloc (double **vec, int n);
void freevec (double *vec);
double sphdist(double latx,double laty,double longx,double longy,double R);
void distSphere(int* len, double* latitude,double* longitude,double* dist, double* R);
void distSphereCond(int* len, double* latitude,double* longitude,int* fac,double* dist, double* R);
void contig01(int* len,double* ID, double* nextID, double* res);

