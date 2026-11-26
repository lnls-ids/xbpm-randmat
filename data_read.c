#include "prm_def.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>


/* Return the minimum and maximum values of a vector vv of size nn.
 */
minmax min_and_max (const double * vv, size_t nn)
{
    minmax mm;
    mm.min = vv[0];
    mm.max = vv[0];
    for (size_t ii = 1; ii < nn; ii++)
    {
        if (vv[ii] > mm.max)
            mm.max = vv[ii];
        if (vv[ii] < mm.min)
            mm.min = vv[ii];
    }
    return mm;
}


/* Find index of a value in an array. Returns -1 if not found. */
size_t find_index(const double * arr, size_t n, double value)
{
    for (size_t ii = 0; ii < n; ii++)
    {
        if (arr[ii] == value)
            return ii;
    }
    return (size_t)(-1);
}

/* Check if a site has been visited. Used for debugging.
 */
int site_visited (size_t * idx, size_t ic, size_t ivisit)
{
    for (size_t ii = 0; ii < ic; ii++)
    {
        if (ivisit == idx[ii])
        {
            printf(" True! ii = %zu, ivisit = %zu, idx = %zu\n",
                ii, ivisit, idx[ii]);
            return 1;
        }
    }
    printf(" False! ivisit = %zu, idx = %zu\n", ivisit, idx[ic]);
    return 0;
}


/* Exchange the values of two integer variables (a and b).
 */
void exchange_values(size_t * a, size_t * b)
{
    size_t tmp = *a;
    *a = *b;
    *b = tmp;
}


/* Given two arrays, hh and vv, with horizontal and vertical positions
 * of each site (out of nsites) _on a grid_, return an index array idx
 * of integers which maps the order through lines and columns
 * (from lower lines and columns to higher ones). It is supposed that 
 * positions given by the same index are correlated, namely, hh[i] and vv[i]
 * correspond to the same site.
 */
size_t * index_order_by_position(double * hh, double * vv, size_t nsites)
{
    size_t ic, jj, imin, a, b;
    
    /* Initialize index array. */
    size_t * idx = calloc(nsites, sizeof(size_t));
    if (idx == NULL)
    {
        printf(" ERROR (index_order_by_position):"
               " could not allocate memory for index array."
               " Aborting.\n");
        exit(-1);
    }

    for (ic = 0; ic < nsites; ic++)
    {
        idx[ic] = ic;
    }

    /* Selection sort by horizontal, then vertical positions, ascending. */
    for (ic = 0; ic + 1 < nsites; ic++)
    {
        imin = ic;
        for (jj = ic + 1; jj < nsites; jj++)
        {
            a = idx[jj];
            b = idx[imin];
            if (hh[a] < hh[b] || (hh[a] == hh[b] && vv[a] < vv[b]))
            {
                imin = jj;
            }
        }
        /* Rearrange order in index array. */
        exchange_values(&idx[ic], &idx[imin]);
    }

    return idx;
}


/* Create an index structure for the ROI.
 */
roi_struct roi_indexation (const dataset * ds, xbpm_prm * prm)
{
    size_t ord_idx, ii;
    size_t * roisite;
    double rfrom, rto;

    minmax mm_h = min_and_max(ds->nom_h, ds->nsites);
    minmax mm_v = min_and_max(ds->nom_v, ds->nsites);
    rfrom = ds->nom_h[prm->roi_from];
    rto   = ds->nom_h[prm->roi_to];
    if (rfrom < mm_h.min || rto > mm_h.max ||
        rfrom < mm_v.min || rto > mm_v.max)
    {
        printf(" WARNING (roi_indexation): ROI interval [%.4lf, %.4lf]"
               " is out of bounds.\n"
               " Horizontal min/max = [%.4lf, %.4lf]\n"
               " Vertical   min/max = [%.4lf, %.4lf]\n",
               rfrom, rto, mm_h.min, mm_h.max, mm_v.min, mm_v.max);
        printf("Reseting ROI to safety range:\n");
        rfrom = (mm_h.min < mm_v.min) ? mm_h.min : mm_v.min;
        rto   = (mm_h.max < mm_v.max) ? mm_h.max : mm_v.max;
        prm->roi_from = find_index(ds->nom_h, ds->nsites, rfrom);
        prm->roi_to   = find_index(ds->nom_h, ds->nsites, rto);
        printf(" New ROI interval = [%.4lf, %.4lf]\t (indices: [%d, %d])",
                rfrom, rto, prm->roi_from, prm->roi_to);
    }

    /* Initialize ROI structure. */
    roi_struct roi;
    roi.nsites = 0;
    roi.idx = NULL;
    roisite = calloc(ds->nsites, sizeof(size_t));
    if (roisite == NULL)
    {
        printf(" ERROR (roi_indexation):"
               " could not allocate memory for ROI index array."
               " Aborting.\n");
        exit(-1);
    }

    /* Run through all sites. */
    size_t icount = 0;
    for (ii = 0; ii < ds->nsites; ii++)
    {
        /* Index of grid-ordered sites. */
        ord_idx = ds->ord_sites[ii];

        /* Horizontal range. If site is within horizontal interval,
         * check whether it is in vertical interval as well.*/
        if (ds->nom_h[ord_idx] >= rfrom && 
            ds->nom_h[ord_idx] <= rto)
        {
            /* Vertical range. If site is within vertical interval, 
             * it is added to the ROI. */
            if (ds->nom_v[ord_idx] >= rfrom &&
                ds->nom_v[ord_idx] <= rto)
            {
                roisite[icount++] = ord_idx;
            }
        }
    }

    roi.nsites = icount;
    if (roi.nsites < 2)
    {
        printf(" WARNING (roi_indexation): ROI contains %zu site(s);"
               " at least 2 are required to scale positions."
               " Positions will be left unscaled.\n", roi.nsites);
    }
    roi.idx = calloc(roi.nsites, sizeof(size_t));
    memcpy(roi.idx, roisite, roi.nsites * sizeof(size_t));
    free(roisite);
    return roi;
}


/* Normalize matrix by its first element. */
void matrix_normalize(double * mat)
{
    double first = mat[0];
    for (size_t ii = 0; ii < 16; ii++)
    {
        mat[ii] /= first;
    }
}


/* Read matrix from file.
 */
void matrix_read(char * matfile, double * mat)
{
    size_t ii;
    FILE * df = fopen(matfile, "r");

    for(ii = 0; ii < 4; ii++)
    {
        if(! fscanf(df, "%lf %lf %lf %lf",
            &mat[4 * ii], &mat[4 * ii + 1],
            &mat[4 * ii + 2], &mat[4 * ii + 3]))
        {
            printf(" WARNING (at matrix read) : could not read"
                " from file %s at line (%zu)", matfile, ii);
        }        
    }    
    matrix_normalize(mat);
    fclose(df);
}    


/* Read data from file.
 */
dataset data_read(xbpm_prm * prm)
{
    FILE * df = fopen(prm->datafile, "r");
    char line[MAX_LINE];
    char * pd, * parse;
    dataset ds;
    size_t nsite = 0;
    
    /* Check when opening data file. */
    if (df == NULL)
    {
        perror(prm->datafile);
        printf("##### (data_read) file: '%s'\n"
            "ERROR: Aborting.\n\n", prm->datafile);
            exit(-1);
    }

    /* Allocate space for data. */
    ds.nsites = prm->nsites;

    ds.nom_h = calloc(prm->nsites, sizeof(double));
    ds.nom_v = calloc(prm->nsites, sizeof(double));

    ds.to    = calloc(prm->nsites, sizeof(double));
    ds.ti    = calloc(prm->nsites, sizeof(double));
    ds.bi    = calloc(prm->nsites, sizeof(double));
    ds.bo    = calloc(prm->nsites, sizeof(double));

    ds.sto   = calloc(prm->nsites, sizeof(double));
    ds.sti   = calloc(prm->nsites, sizeof(double));
    ds.sbi   = calloc(prm->nsites, sizeof(double));
    ds.sbo   = calloc(prm->nsites, sizeof(double));

    if (ds.nom_h == NULL || ds.nom_v == NULL ||
        ds.to    == NULL || ds.ti    == NULL ||
        ds.bi    == NULL || ds.bo    == NULL ||
        ds.sto   == NULL || ds.sti   == NULL ||
        ds.sbi   == NULL || ds.sbo   == NULL)
    {
        printf(" ERROR (data_read): could not allocate memory"
            " for data arrays. Aborting.\n");
        exit(-1);
    }

    while (fgets(line, sizeof(line), df) != NULL)
    {
        parse = line;

        /* Skip empty lines. */
        if (line[0] == '\n')
            continue;
        
        ds.nom_h[nsite] = atof(strtok_r(parse, " ", &pd));
        ds.nom_v[nsite] = atof(strtok_r(NULL, " ", &pd));

        ds.to[nsite]    = atof(strtok_r(NULL, " ", &pd));
        ds.ti[nsite]    = atof(strtok_r(NULL, " ", &pd));        
        ds.bi[nsite]    = atof(strtok_r(NULL, " ", &pd));
        ds.bo[nsite]    = atof(strtok_r(NULL, " ", &pd));
        
        ds.sto[nsite]   = atof(strtok_r(NULL, " ", &pd));
        ds.sti[nsite]   = atof(strtok_r(NULL, " ", &pd));
        ds.sbi[nsite]   = atof(strtok_r(NULL, " ", &pd));
        ds.sbo[nsite]   = atof(strtok_r(NULL, " ", &pd));

        nsite++;
    }

    ds.ord_sites = index_order_by_position(ds.nom_h, ds.nom_v, ds.nsites);
    ds.roi = roi_indexation(&ds, prm);

    fclose(df);
    return ds;
}