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

# include "distSphere.h"
# define TOL 1.0e-20

void vecalloc (double **vec, int n){
    if ( (*vec = (double *) calloc(n+1, sizeof(double))) != 0) {
        **vec = n;
        return;
    }
    else {
        return;
    }
}
void freevec (double *vec){
    free((char *) vec);
}
double sphdist(double latx,double laty,double longx,double longy,double R){
    return R*acos(cos(latx)*cos(laty)*cos(longy-longx)+sin(latx)*sin(laty));
}
void distSphere(int* len, double* latitude,double* longitude,double* dist, double* R){
  int i,j,n,k;
  double r;
  n = *len;
  r = *R;
  k =0;
  for(j=0; j<n;j++)
    for(i=j+1; i < n;i++){
      dist[k]= sphdist(latitude[i],latitude[j],longitude[i],longitude[j],r);
      k++;
      }
}
void distSphereCond(int* len, double* latitude,double* longitude,int* fac,double* dist, double* R){
  int i,j,n,k;
  double r;
  n = *len;
  r = *R;
  k =0;
  for(j=0; j<n;j++)
    for(i=j+1; i < n;i++){
      if(fac[i]==fac[j])
        dist[k]= sphdist(latitude[i],latitude[j],longitude[i],longitude[j],r);
      else
        dist[k]= 1/TOL;
      k++;
      }
}
// contiguity matrix
void contig01(int* len,double* ID, double* nextID, double* mat01){
  int i,j,n;
  double *A;
  n = *len;
  vecalloc(&A,n*n);
  for(i=0;i < n;i++)
    for(j=0;j < n ; j++){
      if(ID[i] == nextID[j])
        A[j+n*i] = 1;
      else
        A[j+n*i] = 0;
      }
  for(i=0;i<n;i++)
    for(j=0;j <n;j++)
      mat01[i+(j*n)] = A[i+(j*n)] + A[j+(i*n)];
  freevec(A);
}





