#### Verifikasi DRF untuk respons kontinu
#### Bagian A: verifikasi kode; Bagian B: simulasi kinerja
#### Cukup ubah DRF_SRC dan FOLDER, lalu Source

library(randomForest)
library(parallel)

TAHAP  <- "penuh"       # "uji_waktu" (1 ulangan per kondisi) atau "penuh"
N_INTI <- 3

BASIS   <- Sys.getenv("DRF_BASIS", unset = "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF")
DRF_SRC <- file.path(BASIS, "DRF", "src")   # folder src DRF Han
FOLDER  <- file.path(BASIS, "HASIL", "verifikasi_DRF")
dir.create(FOLDER, showWarnings = FALSE, recursive = TRUE)


#### Code A0. Dua file DRF regresi (regrf.c dan regTree.c Han dengan perubahan inti)

REGRF_DRF <- r"---(/*******************************************************************
   Copyright (C) 2001-2015 Leo Breiman, Adele Cutler and Merck & Co., Inc.

   This program is free software; you can redistribute it and/or
   modify it under the terms of the GNU General Public License
   as published by the Free Software Foundation; either version 2
   of the License, or (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
*******************************************************************/

#include <R.h>
#include "rf.h"

void simpleLinReg(int nsample, double *x, double *y, double *coef,
		  double *mse, int *hasPred);


void regRF(double *x, double *y, int *xdim, int *sampsize,
	   int *nthsize, int *nrnodes, int *nTree, int *mtry, int *imp,
	   int *cat, int *maxcat, int *jprint, int *doProx, int *oobprox,
           int *biasCorr, double *yptr, double *errimp, double *impmat,
           double *impSD, double *prox, int *treeSize, int *nodestatus,
           int *lDaughter, int *rDaughter, double *avnode, int *mbest,
           double *upper, double *mse, int *keepf, int *replace,
           int *testdat, double *xts, int *nts, double *yts, int *labelts,
           double *yTestPred, double *proxts, double *msets, double *coef,
           int *nout, int *inbag) {
    /*************************************************************************
   Input:
   mdim=number of variables in data set
   nsample=number of cases

   nthsize=number of cases in a node below which the tree will not split,
   setting nthsize=5 generally gives good results.

   nTree=number of trees in run.  200-500 gives pretty good results

   mtry=number of variables to pick to split on at each node.  mdim/3
   seems to give genrally good performance, but it can be
   altered up or down

   imp=1 turns on variable importance.  This is computed for the
   mth variable as the percent rise in the test set mean sum-of-
   squared errors when the mth variable is randomly permuted.

  *************************************************************************/

    double errts = 0.0, averrb, meanY, meanYts, varY, varYts, r, xrand,
	errb = 0.0, resid=0.0, ooberr, ooberrperm, delta, *resOOB;

    double *yb, *xtmp, *xb, *ytr, *ytree, *tgini;

    int k, m, mr, n, nOOB, j, jout, idx, ntest, last, ktmp, nPerm,
        nsample, mdim, keepF, keepInbag;
    int *oobpair, varImp, localImp, *varUsed;

    int *in, *nind, *nodex, *nodexts;

    nsample = xdim[0];
    mdim = xdim[1];
    ntest = *nts;
    varImp = imp[0];
    localImp = imp[1];
    nPerm = imp[2];
    keepF = keepf[0];
    keepInbag = keepf[1];

    if (*jprint == 0) *jprint = *nTree + 1;

    yb         = (double *) S_alloc(*sampsize, sizeof(double));
    xb         = (double *) S_alloc(mdim * *sampsize, sizeof(double));
    ytr        = (double *) S_alloc(nsample, sizeof(double));
    xtmp       = (double *) S_alloc(nsample, sizeof(double));
    resOOB     = (double *) S_alloc(nsample, sizeof(double));

    in        = (int *) S_alloc(nsample, sizeof(int));
    nodex      = (int *) S_alloc(nsample, sizeof(int));
    varUsed    = (int *) S_alloc(mdim, sizeof(int));
    nind = *replace ? NULL : (int *) S_alloc(nsample, sizeof(int));

    if (*testdat) {
	ytree      = (double *) S_alloc(ntest, sizeof(double));
	nodexts    = (int *) S_alloc(ntest, sizeof(int));
    }
    oobpair = (*doProx && *oobprox) ?
	(int *) S_alloc(nsample * nsample, sizeof(int)) : NULL;

    /* If variable importance is requested, tgini points to the second
       "column" of errimp, otherwise it's just the same as errimp. */
    tgini = varImp ? errimp + mdim : errimp;

    averrb = 0.0;
    meanY = 0.0;
    varY = 0.0;

    zeroDouble(yptr, nsample);
    zeroInt(nout, nsample);
    for (n = 0; n < nsample; ++n) {
	varY += n * (y[n] - meanY)*(y[n] - meanY) / (n + 1);
	meanY = (n * meanY + y[n]) / (n + 1);
    }
    varY /= nsample;

    varYts = 0.0;
    meanYts = 0.0;
    if (*testdat) {
	for (n = 0; n < ntest; ++n) {
	    varYts += n * (yts[n] - meanYts)*(yts[n] - meanYts) / (n + 1);
	    meanYts = (n * meanYts + yts[n]) / (n + 1);
	}
	varYts /= ntest;
    }

    if (*doProx) {
        zeroDouble(prox, nsample * nsample);
	if (*testdat) zeroDouble(proxts, ntest * (nsample + ntest));
    }

    if (varImp) {
        zeroDouble(errimp, mdim * 2);
	if (localImp) zeroDouble(impmat, nsample * mdim);
    } else {
        zeroDouble(errimp, mdim);
    }
    if (*labelts) zeroDouble(yTestPred, ntest);

    /* print header for running output */
    if (*jprint <= *nTree) {
	Rprintf("     |      Out-of-bag   ");
	if (*testdat) Rprintf("|       Test set    ");
	Rprintf("|\n");
	Rprintf("Tree |      MSE  %%Var(y) ");
	if (*testdat) Rprintf("|      MSE  %%Var(y) ");
	Rprintf("|\n");
    }
    GetRNGstate();
    /*************************************
     * Start the loop over trees.
     *************************************/
    for (j = 0; j < *nTree; ++j) {
		idx = keepF ? j * *nrnodes : 0;
		zeroInt(in, nsample);
        zeroInt(varUsed, mdim);
        /* DRF: tanpa bootstrap tingkat pohon, setiap pohon memuat seluruh data */
		for (n = 0; n < nsample; ++n) in[n] = 1;
		if (keepInbag) {
			for (n = 0; n < nsample; ++n) inbag[n + j * nsample] = in[n];
		}
        /* grow the regression tree */
		regTree(x, y, mdim, nsample, lDaughter + idx, rDaughter + idx,
                upper + idx, avnode + idx, nodestatus + idx, *nrnodes,
                treeSize + j, *nthsize, *mtry, mbest + idx, cat, tgini,
                varUsed);
        /* predict the OOB data with the current tree */
		/* ytr is the prediction on OOB data by the current tree */
		predictRegTree(x, nsample, mdim, lDaughter + idx,
                       rDaughter + idx, nodestatus + idx, ytr, upper + idx,
                       avnode + idx, mbest + idx, treeSize[j], cat, *maxcat,
                       nodex);
		/* yptr is the aggregated prediction by all trees grown so far */
		errb = 0.0;
		ooberr = 0.0;
		jout = 0; /* jout is the number of cases that has been OOB so far */
		nOOB = 0; /* nOOB is the number of OOB samples for this tree */
		for (n = 0; n < nsample; ++n) {
			if (in[n] == 0) {
				nout[n]++;
                nOOB++;
				yptr[n] = ((nout[n]-1) * yptr[n] + ytr[n]) / nout[n];
				resOOB[n] = ytr[n] - y[n];
                ooberr += resOOB[n] * resOOB[n];
			}
            if (nout[n]) {
				jout++;
				errb += (y[n] - yptr[n]) * (y[n] - yptr[n]);
			}
		}
		errb /= jout;
		/* Do simple linear regression of y on yhat for bias correction. */
		if (*biasCorr) simpleLinReg(nsample, yptr, y, coef, &errb, nout);

		/* predict testset data with the current tree */
		if (*testdat) {
			predictRegTree(xts, ntest, mdim, lDaughter + idx,
						   rDaughter + idx, nodestatus + idx, ytree,
                           upper + idx, avnode + idx,
						   mbest + idx, treeSize[j], cat, *maxcat, nodexts);
			/* ytree is the prediction for test data by the current tree */
			/* yTestPred is the average prediction by all trees grown so far */
			errts = 0.0;
			for (n = 0; n < ntest; ++n) {
				yTestPred[n] = (j * yTestPred[n] + ytree[n]) / (j + 1);
			}
            /* compute testset MSE */
			if (*labelts) {
				for (n = 0; n < ntest; ++n) {
					resid = *biasCorr ?
                        yts[n] - (coef[0] + coef[1]*yTestPred[n]) :
                        yts[n] - yTestPred[n];
					errts += resid * resid;
				}
				errts /= ntest;
			}
		}
        /* Print running output. */
		if ((j + 1) % *jprint == 0) {
			Rprintf("%4d |", j + 1);
			Rprintf(" %8.4g %8.2f ", errb, 100 * errb / varY);
			if(*labelts == 1) Rprintf("| %8.4g %8.2f ",
									  errts, 100.0 * errts / varYts);
			Rprintf("|\n");
		}
		mse[j] = errb;
		if (*labelts) msets[j] = errts;

		/*  DO PROXIMITIES */
		if (*doProx) {
			computeProximity(prox, *oobprox, nodex, in, oobpair, nsample);
			/* proximity for test data */
			if (*testdat) {
                /* In the next call, in and oobpair are not used. */
                computeProximity(proxts, 0, nodexts, in, oobpair, ntest);
				for (n = 0; n < ntest; ++n) {
					for (k = 0; k < nsample; ++k) {
						if (nodexts[n] == nodex[k]) {
							proxts[n + ntest * (k+ntest)] += 1.0;
						}
					}
				}
			}
		}

		/* Variable importance */
		if (varImp) {
			for (mr = 0; mr < mdim; ++mr) {
                if (varUsed[mr]) { /* Go ahead if the variable is used */
                    /* make a copy of the m-th variable into xtmp */
                    for (n = 0; n < nsample; ++n)
                        xtmp[n] = x[mr + n * mdim];
                    ooberrperm = 0.0;
                    for (k = 0; k < nPerm; ++k) {
                        permuteOOB(mr, x, in, nsample, mdim);
                        predictRegTree(x, nsample, mdim, lDaughter + idx,
                                       rDaughter + idx, nodestatus + idx, ytr,
                                       upper + idx, avnode + idx, mbest + idx,
                                       treeSize[j], cat, *maxcat, nodex);
                        for (n = 0; n < nsample; ++n) {
                            if (in[n] == 0) {
                                r = ytr[n] - y[n];
                                ooberrperm += r * r;
                                if (localImp) {
                                    impmat[mr + n * mdim] +=
                                        (r*r - resOOB[n]*resOOB[n]) / nPerm;
                                }
                            }
                        }
                    }
                    delta = (ooberrperm / nPerm - ooberr) / nOOB;
                    errimp[mr] += delta;
                    impSD[mr] += delta * delta;
                    /* copy original data back */
                    for (n = 0; n < nsample; ++n)
                        x[mr + n * mdim] = xtmp[n];
                }
            }
        }
    }
    PutRNGstate();
    /* end of tree iterations=======================================*/

    if (*biasCorr) {  /* bias correction for predicted values */
		for (n = 0; n < nsample; ++n) {
			if (nout[n]) yptr[n] = coef[0] + coef[1] * yptr[n];
		}
		if (*testdat) {
			for (n = 0; n < ntest; ++n) {
				yTestPred[n] = coef[0] + coef[1] * yTestPred[n];
			}
		}
    }

    if (*doProx) {
		for (n = 0; n < nsample; ++n) {
			for (k = n + 1; k < nsample; ++k) {
                prox[nsample*k + n] /= *oobprox ?
                    (oobpair[nsample*k + n] > 0 ? oobpair[nsample*k + n] : 1) :
                    *nTree;
                prox[nsample * n + k] = prox[nsample * k + n];
            }
			prox[nsample * n + n] = 1.0;
        }
		if (*testdat) {
			for (n = 0; n < ntest; ++n)
				for (k = 0; k < ntest + nsample; ++k)
					proxts[ntest*k + n] /= *nTree;
		}
    }

    if (varImp) {
		for (m = 0; m < mdim; ++m) {
			errimp[m] = errimp[m] / *nTree;
			impSD[m] = sqrt( ((impSD[m] / *nTree) -
							  (errimp[m] * errimp[m])) / *nTree );
			if (localImp) {
                for (n = 0; n < nsample; ++n) {
                    impmat[m + n * mdim] /= nout[n];
                }
			}
        }
    }
    for (m = 0; m < mdim; ++m) tgini[m] /= *nTree;
}

/*----------------------------------------------------------------------*/
void regForest(double *x, double *ypred, int *mdim, int *n,
               int *ntree, int *lDaughter, int *rDaughter,
               int *nodestatus, int *nrnodes, double *xsplit,
               double *avnodes, int *mbest, int *treeSize, int *cat,
               int *maxcat, int *keepPred, double *allpred, int *doProx,
               double *proxMat, int *nodes, int *nodex) {
    int i, j, idx1, idx2, *junk;
    double *ytree;

    junk = NULL;
    ytree = (double *) S_alloc(*n, sizeof(double));
    if (*nodes) {
	zeroInt(nodex, *n * *ntree);
    } else {
	zeroInt(nodex, *n);
    }
    if (*doProx) zeroDouble(proxMat, *n * *n);
    if (*keepPred) zeroDouble(allpred, *n * *ntree);
    idx1 = 0;
    idx2 = 0;
    for (i = 0; i < *ntree; ++i) {
	zeroDouble(ytree, *n);
	predictRegTree(x, *n, *mdim, lDaughter + idx1, rDaughter + idx1,
                       nodestatus + idx1, ytree, xsplit + idx1,
                       avnodes + idx1, mbest + idx1, treeSize[i], cat, *maxcat,
                       nodex + idx2);

	for (j = 0; j < *n; ++j) ypred[j] += ytree[j];
	if (*keepPred) {
	    for (j = 0; j < *n; ++j) allpred[j + i * *n] = ytree[j];
	}
	/* if desired, do proximities for this round */
	if (*doProx) computeProximity(proxMat, 0, nodex + idx2, junk,
				      junk, *n);
	idx1 += *nrnodes; /* increment the offset */
	if (*nodes) idx2 += *n;
    }
    for (i = 0; i < *n; ++i) ypred[i] /= *ntree;
    if (*doProx) {
	for (i = 0; i < *n; ++i) {
	    for (j = i + 1; j < *n; ++j) {
                proxMat[i + j * *n] /= *ntree;
		proxMat[j + i * *n] = proxMat[i + j * *n];
	    }
	    proxMat[i + i * *n] = 1.0;
	}
    }
}

void simpleLinReg(int nsample, double *x, double *y, double *coef,
		  double *mse, int *hasPred) {
/* Compute simple linear regression of y on x, returning the coefficients,
   the average squared residual, and the predicted values (overwriting y). */
    int i, nout = 0;
    double sxx=0.0, sxy=0.0, xbar=0.0, ybar=0.0;
    double dx = 0.0, dy = 0.0, py=0.0;

    for (i = 0; i < nsample; ++i) {
	if (hasPred[i]) {
	    nout++;
	    xbar += x[i];
	    ybar += y[i];
	}
    }
    xbar /= nout;
    ybar /= nout;

    for (i = 0; i < nsample; ++i) {
	if (hasPred[i]) {
	    dx = x[i] - xbar;
	    dy = y[i] - ybar;
	    sxx += dx * dx;
	    sxy += dx * dy;
	}
    }
    coef[1] = sxy / sxx;
    coef[0] = ybar - coef[1] * xbar;

    *mse = 0.0;
    for (i = 0; i < nsample; ++i) {
	if (hasPred[i]) {
            py = coef[0] + coef[1] * x[i];
	    dy = y[i] - py;
	    *mse += dy * dy;
            /* y[i] = py; */
	}
    }
    *mse /= nout;
    return;
}
)---"

REGTREE_DRF <- r"---(/*******************************************************************
   Copyright (C) 2001-7 Leo Breiman, Adele Cutler and Merck & Co., Inc.

   This program is free software; you can redistribute it and/or
   modify it under the terms of the GNU General Public License
   as published by the Free Software Foundation; either version 2
   of the License, or (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
*******************************************************************/

/******************************************************************
 * buildtree and findbestsplit routines translated from Leo's
 * original Fortran code.
 *
 *      copyright 1999 by leo Breiman
 *      this is free software and can be used for any purpose.
 *      It comes with no guarantee.
 *
 ******************************************************************/
#include <Rmath.h>
#include <R.h>
#include "rf.h"

void regTree(double *x, double *y, int mdim, int nsample, int *lDaughter,
             int *rDaughter,
             double *upper, double *avnode, int *nodestatus, int nrnodes,
             int *treeSize, int nthsize, int mtry, int *mbest, int *cat,
	     double *tgini, int *varUsed) {
    int i, j, k, m, ncur, *jdex, *nodestart, *nodepop;
    int ndstart, ndend, ndendl, nodecnt, jstat, msplit;
    double d, ss, av, decsplit, ubest, sumnode;

    nodestart = (int *) Calloc(nrnodes, int);
    nodepop   = (int *) Calloc(nrnodes, int);

    /* initialize some arrays for the tree */
    zeroInt(nodestatus, nrnodes);
    zeroInt(nodestart, nrnodes);
    zeroInt(nodepop, nrnodes);
    zeroDouble(avnode, nrnodes);

    jdex = (int *) Calloc(nsample, int);
    for (i = 1; i <= nsample; ++i) jdex[i-1] = i;

    ncur = 0;
    nodestart[0] = 0;
    nodepop[0] = nsample;
    nodestatus[0] = NODE_TOSPLIT;

    /* compute mean and sum of squares for Y */
    av = 0.0;
    ss = 0.0;
    for (i = 0; i < nsample; ++i) {
		d = y[jdex[i] - 1];
		ss += i * (av - d) * (av - d) / (i + 1);
		av = (i * av + d) / (i + 1);
    }
    avnode[0] = av;

    /* start main loop */
    for (k = 0; k < nrnodes - 2; ++k) {
		if (k > ncur || ncur >= nrnodes - 2) break;
		/* skip if the node is not to be split */
		if (nodestatus[k] != NODE_TOSPLIT) continue;

#ifdef RF_DEBUG
		Rprintf("regTree: k=%d, av=%f, ss=%f\n", k, av, ss);
#endif

		/* initialize for next call to findbestsplit */
		ndstart = nodestart[k];
		ndend = ndstart + nodepop[k] - 1;
		nodecnt = nodepop[k];
		sumnode = nodecnt * avnode[k];
		jstat = 0;
		decsplit = 0.0;
		
#ifdef RF_DEBUG
		Rprintf("before findBestSplit: ndstart=%d, ndend=%d, jstat=%d, decsplit=%f\n",
				ndstart, ndend, jstat, decsplit);
#endif

		findBestSplit(x, jdex, y, mdim, nsample, ndstart, ndend, &msplit,
                      &decsplit, &ubest, &ndendl, &jstat, mtry, sumnode,
                      nodecnt, cat);
#ifdef RF_DEBUG
		Rprintf(" after findBestSplit: ndstart=%d, ndend=%d, jstat=%d, decsplit=%f, msplit=%d\n",
				ndstart, ndend, jstat, decsplit, msplit);

#endif
		if (jstat == 1) {
			/* Node is terminal: Mark it as such and move on to the next. */
			nodestatus[k] = NODE_TERMINAL;
			continue;
		}
        /* Found the best split. */
        mbest[k] = msplit;
        varUsed[msplit - 1] = 1;
		upper[k] = ubest;
		tgini[msplit - 1] += decsplit;
		nodestatus[k] = NODE_INTERIOR;
		
		/* leftnode no.= ncur+1, rightnode no. = ncur+2. */
		nodepop[ncur + 1] = ndendl - ndstart + 1;
		nodepop[ncur + 2] = ndend - ndendl;
		nodestart[ncur + 1] = ndstart;
		nodestart[ncur + 2] = ndendl + 1;
		
		/* compute mean and sum of squares for the left daughter node */
		av = 0.0;
		ss = 0.0;
		for (j = ndstart; j <= ndendl; ++j) {
			d = y[jdex[j]-1];
			m = j - ndstart;
			ss += m * (av - d) * (av - d) / (m + 1);
			av = (m * av + d) / (m+1);
		}
		avnode[ncur+1] = av;
		nodestatus[ncur+1] = NODE_TOSPLIT;
		if (nodepop[ncur + 1] <= nthsize) {
			nodestatus[ncur + 1] = NODE_TERMINAL;
		}

		/* compute mean and sum of squares for the right daughter node */
		av = 0.0;
		ss = 0.0;
		for (j = ndendl + 1; j <= ndend; ++j) {
			d = y[jdex[j]-1];
			m = j - (ndendl + 1);
			ss += m * (av - d) * (av - d) / (m + 1);
			av = (m * av + d) / (m + 1);
		}
		avnode[ncur + 2] = av;
		nodestatus[ncur + 2] = NODE_TOSPLIT;
		if (nodepop[ncur + 2] <= nthsize) {
			nodestatus[ncur + 2] = NODE_TERMINAL;
		}
		
		/* map the daughter nodes */
		lDaughter[k] = ncur + 1 + 1;
		rDaughter[k] = ncur + 2 + 1;
		/* Augment the tree by two nodes. */
		ncur += 2;
#ifdef RF_DEBUG
		Rprintf(" after split: ldaughter=%d, rdaughter=%d, ncur=%d\n",
				lDaughter[k], rDaughter[k], ncur);
#endif

    }
    *treeSize = nrnodes;
    for (k = nrnodes - 1; k >= 0; --k) {
        if (nodestatus[k] == 0) (*treeSize)--;
        if (nodestatus[k] == NODE_TOSPLIT) {
            nodestatus[k] = NODE_TERMINAL;
        }
    }
    Free(nodestart);
    Free(jdex);
    Free(nodepop);
}

/*--------------------------------------------------------------*/
void findBestSplit(double *x, int *jdex, double *y, int mdim, int nsample,
		   int ndstart, int ndend, int *msplit, double *decsplit,
		   double *ubest, int *ndendl, int *jstat, int mtry,
		   double sumnode, int nodecnt, int *cat) {
    int last, ncat[MAX_CAT], icat[MAX_CAT], lc, nl, nr, npopl, npopr;
    int i, j, kv, l, *mind, *ncase, *jb;
    double *xt, *ut, *v, *yl, sumcat[MAX_CAT], avcat[MAX_CAT], tavcat[MAX_CAT], ubestt;
    double sumb;
    double crit, critmax, critvar, suml, sumr, d, critParent;

    ut = (double *) Calloc(nsample, double);
    xt = (double *) Calloc(nsample, double);
    v  = (double *) Calloc(nsample, double);
    yl = (double *) Calloc(nsample, double);
    mind  = (int *) Calloc(mdim, int);
    ncase = (int *) Calloc(nsample, int);
    jb    = (int *) Calloc(nsample, int);
    zeroDouble(avcat, MAX_CAT);
    zeroDouble(tavcat, MAX_CAT);

    /* DRF: bila isi simpul >= 10% n, pemisah dicari dari sampel bootstrap
       kasus di simpul (jb); bila tidak, jb = jdex seperti RF biasa */
    for (j = 0; j < nsample; ++j) jb[j] = jdex[j];
    sumb = 0.0;
    for (j = ndstart; j <= ndend; ++j) {
        if (nodecnt >= 0.1 * nsample)
            jb[j] = jdex[ndstart + (int) (unif_rand() * nodecnt)];
        sumb += y[jb[j] - 1];
    }

    /* START BIG LOOP */
    *msplit = -1;
    *decsplit = 0.0;
    critmax = 0.0;
    ubestt = 0.0;
    for (i=0; i < mdim; ++i) mind[i] = i;

    last = mdim - 1;
    for (i = 0; i < mtry; ++i) {
		critvar = 0.0;
		j = (int) (unif_rand() * (last+1));
		kv = mind[j];
        swapInt(mind[j], mind[last]);
		last--;
		
		lc = cat[kv];
		if (lc == 1) {
			/* numeric variable */
			for (j = ndstart; j <= ndend; ++j) {
				xt[j] = x[kv + (jb[j] - 1) * mdim];
				yl[j] = y[jb[j] - 1];
			}
		} else {
			/* categorical variable */
            zeroInt(ncat, MAX_CAT);
			zeroDouble(sumcat, MAX_CAT);
			for (j = ndstart; j <= ndend; ++j) {
				l = (int) x[kv + (jb[j] - 1) * mdim];
				sumcat[l - 1] += y[jb[j] - 1];
				ncat[l - 1] ++;
			}
            /* Compute means of Y by category. */
			for (j = 0; j < lc; ++j) {
				avcat[j] = ncat[j] ? sumcat[j] / ncat[j] : 0.0;
			}
            /* Make the category mean the `pseudo' X data. */
			for (j = 0; j < nsample; ++j) {
				xt[j] = avcat[(int) x[kv + (jb[j] - 1) * mdim] - 1];
				yl[j] = y[jb[j] - 1];
			}
		}
        /* copy the x data in this node. */
		for (j = ndstart; j <= ndend; ++j) v[j] = xt[j];
		for (j = 1; j <= nsample; ++j) ncase[j - 1] = j;
		R_qsort_I(v, ncase, ndstart + 1, ndend + 1);
		if (v[ndstart] >= v[ndend]) continue;
		/* ncase(n)=case number of v nth from bottom */
		/* Start from the right and search to the left. */
		critParent = sumb * sumb / nodecnt;
		suml = 0.0;
		sumr = sumb;
		npopl = 0;
		npopr = nodecnt;
		crit = 0.0;
		/* Search through the "gaps" in the x-variable. */
		for (j = ndstart; j <= ndend - 1; ++j) {
			d = yl[ncase[j] - 1];
			suml += d;
			sumr -= d;
			npopl++;
			npopr--;
			if (v[j] < v[j+1]) {
				crit = (suml * suml / npopl) + (sumr * sumr / npopr) -
					critParent;
				if (crit > critvar) {
					ubestt = (v[j] + v[j+1]) / 2.0;
					critvar = crit;
				}
			}
		}
		if (critvar > critmax) {
			*ubest = ubestt;
			*msplit = kv + 1;
			critmax = critvar;
			/* DRF: aturan pemisah diterapkan ke kasus asli simpul */
			for (j = ndstart; j <= ndend; ++j) {
				ut[j] = (lc == 1) ? x[kv + (jdex[j] - 1) * mdim] :
					avcat[(int) x[kv + (jdex[j] - 1) * mdim] - 1];
			}
			if (cat[kv] > 1) {
				for (j = 0; j < cat[kv]; ++j) tavcat[j] = avcat[j];
			}
		}
    }
    *decsplit = critmax;

    /* If best split can not be found, set to terminal node and return. */
    if (*msplit != -1) {
        nl = ndstart;
        for (j = ndstart; j <= ndend; ++j) {
            if (ut[j] <= *ubest) {
                nl++;
                ncase[nl-1] = jdex[j];
            }
        }
        *ndendl = imax2(nl - 1, ndstart);
        nr = *ndendl + 1;
        for (j = ndstart; j <= ndend; ++j) {
            if (ut[j] > *ubest) {
                if (nr >= nsample) break;
                nr++;
                ncase[nr - 1] = jdex[j];
            }
	    }
        if (*ndendl >= ndend) *ndendl = ndend - 1;
        for (j = ndstart; j <= ndend; ++j) jdex[j] = ncase[j];
		
        lc = cat[*msplit - 1];
        if (lc > 1) {
            for (j = 0; j < lc; ++j) {
                icat[j] = (tavcat[j] < *ubest) ? 1 : 0;
            }
            *ubest = pack(lc, icat);
        }
    } else *jstat = 1;
	
    Free(jb);
    Free(ncase);
    Free(mind);
    Free(v);
    Free(yl);
    Free(xt);
    Free(ut);
}

/*====================================================================*/
void predictRegTree(double *x, int nsample, int mdim,
		    int *lDaughter, int *rDaughter, int *nodestatus,
                    double *ypred, double *split, double *nodepred,
                    int *splitVar, int treeSize, int *cat, int maxcat,
                    int *nodex) {
    int i, j, k, m, *cbestsplit;
	double dpack;

    /* decode the categorical splits */
    if (maxcat > 1) {
        cbestsplit = (int *) Calloc(maxcat * treeSize, int);
        zeroInt(cbestsplit, maxcat * treeSize);
        for (i = 0; i < treeSize; ++i) {
            if (nodestatus[i] != NODE_TERMINAL && cat[splitVar[i] - 1] > 1) {
                dpack = split[i];
                /* unpack `npack' into bits */
                /* unpack(dpack, maxcat, cbestsplit + i * maxcat); */
                for (j = 0; j < cat[splitVar[i] - 1]; ++j) {
                	cbestsplit[j + i*maxcat] = ((unsigned long) dpack & 1) ? 1 : 0;
                	dpack = dpack / 2.0 ;
                    /* cbestsplit[j + i*maxcat] = npack & 1; */
                }
            }
        }
    }

    for (i = 0; i < nsample; ++i) {
	k = 0;
	while (nodestatus[k] != NODE_TERMINAL) { /* go down the tree */
	    m = splitVar[k] - 1;
	    if (cat[m] == 1) {
		k = (x[m + i*mdim] <= split[k]) ?
		    lDaughter[k] - 1 : rDaughter[k] - 1;
	    } else {
	        /* Split by a categorical predictor */
	        k = cbestsplit[(int) x[m + i * mdim] - 1 + k * maxcat] ?
                    lDaughter[k] - 1 : rDaughter[k] - 1;
	    }
	}
	/* terminal node: assign prediction and move on to next */
	ypred[i] = nodepred[k];
	nodex[i] = k + 1;
    }
    if (maxcat > 1) Free(cbestsplit);
}
)---"

tulis_bila_beda <- function(teks, berkas) {
  if (!file.exists(berkas) || !identical(readLines(berkas, warn = FALSE), strsplit(teks, "\n")[[1]]))
    writeLines(sub("\n$", "", teks), berkas)
}

stopifnot(file.exists(file.path(DRF_SRC, c("regrf.c", "regTree.c", "rf.c", "rfsub_drf.f",
                                           "classTree.c", "rfutils.c", "rf.h"))))
tulis_bila_beda(REGRF_DRF, file.path(DRF_SRC, "regrf_drf.c"))
tulis_bila_beda(REGTREE_DRF, file.path(DRF_SRC, "regTree_drf.c"))


#### Code A0b. Kompilasi dua pustaka DRF

### DRFasli: kode Han dkk. (2020) tanpa perubahan
### DRFreg : regrf.c dan regTree.c diganti regrf_drf.c dan regTree_drf.c
kompilasi <- function(lib, berkas) {
  termuat <- Filter(function(d) basename(d[["path"]]) == lib, getLoadedDLLs())
  if (length(termuat)) return(termuat[[1]][["name"]])
  f_lib <- file.path(DRF_SRC, lib)
  if (file.exists(f_lib) && all(file.mtime(f_lib) > file.mtime(file.path(DRF_SRC, berkas))))
    return(dyn.load(f_lib)[["name"]])
  lama <- setwd(DRF_SRC)
  on.exit(setwd(lama))
  unlink(c(lib, "*.o"))
  perintah <- paste(shQuote(file.path(R.home("bin"), "R")), "CMD SHLIB -o", lib,
                    paste(berkas, collapse = " "))
  if (system(perintah) != 0) stop("Kompilasi ", lib, " gagal")
  dyn.load(file.path(DRF_SRC, lib))[["name"]]
}

DLL_ASLI <- kompilasi("DRFasli.so", c("classTree.c", "regrf.c", "regTree.c", "rf.c",
                                      "rfsub_drf.f", "rfutils.c"))
DLL_REG  <- kompilasi("DRFreg.so", c("classTree.c", "regrf_drf.c", "regTree_drf.c", "rf.c",
                                     "rfsub_drf.f", "rfutils.c"))
cat("Pustaka termuat:", DLL_ASLI, "dan", DLL_REG, "\n")


#### Code A1. Fungsi DRF Han dkk. (2020) dengan pilihan pustaka (argumen dll)

mylevels <- function(x) if (is.factor(x)) levels(x) else 0
DRF.default <-
  function(x, y=NULL,  xtest=NULL, ytest=NULL, ntree=500,
           mtry=if (!is.null(y) && !is.factor(y))
             max(floor(ncol(x)/3), 1) else floor(sqrt(ncol(x))),
           replace=TRUE, classwt=NULL, cutoff, strata,
           sampsize = if (replace) nrow(x) else ceiling(.632*nrow(x)),
           nodesize = if (!is.null(y) && !is.factor(y)) 5 else 1,
           maxnodes=NULL,
           importance=FALSE, localImp=FALSE, nPerm=1,
           proximity, oob.prox=proximity,
           norm.votes=TRUE, do.trace=FALSE,
           keep.forest=!is.null(y) && is.null(xtest), corr.bias=FALSE,
           keep.inbag=FALSE, dll = DLL_ASLI, ...) {
    addclass <- is.null(y)
    classRF <- addclass || is.factor(y)
    if (!classRF && length(unique(y)) <= 5) {
      warning("The response has five or fewer unique values.  Are you sure you want to do regression?")
    }
    if (classRF && !addclass && length(unique(y)) < 2) 
      stop("Need at least two classes to do classification.")
    n <- nrow(x)
    p <- ncol(x)
    if (n == 0) stop("data (x) has 0 rows")
    x.row.names <- rownames(x)
    x.col.names <- if (is.null(colnames(x))) 1:ncol(x) else colnames(x)
    
    ## overcome R's lazy evaluation:
    keep.forest <- keep.forest
    
    testdat <- !is.null(xtest)
    if (testdat) {
      if (ncol(x) != ncol(xtest)) 
        stop("x and xtest must have same number of columns")
      ntest <- nrow(xtest)
      xts.row.names <- rownames(xtest)
    }
    
    ## Make sure mtry is in reasonable range.
    if (mtry < 1 || mtry > p) 
      warning("invalid mtry: reset to within valid range")
    mtry <- max(1, min(p, round(mtry)))
    if (!is.null(y)) {
      if (length(y) != n) stop("length of response must be the same as predictors")
      addclass <- FALSE
    } else {
      if (!addclass) addclass <- TRUE
      y <- factor(c(rep(1, n), rep(2, n)))
      x <- rbind(x, x)
    }
    
    ## Check for NAs.
    if (any(is.na(x))) stop("NA not permitted in predictors")
    if (testdat && any(is.na(xtest))) stop("NA not permitted in xtest")
    if (any(is.na(y))) stop("NA not permitted in response")
    if (!is.null(ytest) && any(is.na(ytest))) stop("NA not permitted in ytest")
    
    if (is.data.frame(x)) {
      xlevels <- lapply(x, mylevels)
      ncat <- sapply(xlevels, length)
      ## Treat ordered factors as numerics.
      ncat <- ifelse(sapply(x, is.ordered), 1, ncat)
      x <- data.matrix(x)
      if(testdat) {
        if(!is.data.frame(xtest)) 
          stop("xtest must be data frame if x is")
        xfactor <- which(sapply(xtest, is.factor))
        if (length(xfactor) > 0) {
          for (i in xfactor) {
            if (any(! levels(xtest[[i]]) %in% xlevels[[i]])) 
              stop("New factor levels in xtest not present in x")
            xtest[[i]] <- factor(xlevels[[i]][match(xtest[[i]], xlevels[[i]])], levels=xlevels[[i]])
          }
        }
        xtest <- data.matrix(xtest)
      }
    } else {
      ncat <- rep(1, p)
      names(ncat) <- colnames(x)
      xlevels <- as.list(rep(0, p))
    }
    
    maxcat <- max(ncat)
    if (maxcat > 53) stop("Can not handle categorical predictors with more than 53 categories.")
    
    if (classRF) {
      nclass <- length(levels(y))
      
      ## Check for empty classes:
      if (any(table(y) == 0)) stop("Can't have empty classes in y.")
      
      if (!is.null(ytest)) {
        if (!is.factor(ytest)) stop("ytest must be a factor")
        if (!all(levels(y) == levels(ytest))) stop("y and ytest must have the same levels")
      }
      
      if (missing(cutoff)) {
        cutoff <- rep(1 / nclass, nclass)
      } else {
        if (sum(cutoff) > 1 || sum(cutoff) < 0 || !all(cutoff > 0) || length(cutoff) != nclass) {
          stop("Incorrect cutoff specified.")
        }
        if (!is.null(names(cutoff))) {
          if (!all(names(cutoff) %in% levels(y))) { stop("Wrong name(s) for cutoff") }
          cutoff <- cutoff[levels(y)]
        }
      }
      
      if (!is.null(classwt)) {
        if (length(classwt) != nclass) stop("length of classwt not equal to number of classes")
        
        ## If classwt has names, match to class labels.
        if (!is.null(names(classwt))) {
          if (!all(names(classwt) %in% levels(y))) { stop("Wrong name(s) for classwt") }
          classwt <- classwt[levels(y)]
        }
        
        if (any(classwt <= 0)) stop("classwt must be positive")
        ipi <- 1
      } else {
        classwt <- rep(1, nclass)
        ipi <- 0
      }
    } else addclass <- FALSE
    
    if (missing(proximity)) proximity <- addclass
    if (proximity) {
      prox <- matrix(0.0, n, n)
      proxts <- if (testdat) matrix(0, ntest, ntest + n) else double(1)
    } else {
      prox <- proxts <- double(1)
    }
    
    if (localImp) {
      importance <- TRUE
      impmat <- matrix(0, p, n)
    } else impmat <- double(1)
    
    if (importance) {
      if (nPerm < 1) nPerm <- as.integer(1) else nPerm <- as.integer(nPerm)
      if (classRF) {
        impout <- matrix(0.0, p, nclass + 2)
        impSD <- matrix(0.0, p, nclass + 1)
      } else {
        impout <- matrix(0.0, p, 2)
        impSD <- double(p)
        names(impSD) <- x.col.names
      }
    } else {
      impout <- double(p)
      impSD <- double(1)
    }
    
    nsample <- if (addclass) 2 * n else n
    Stratify <- length(sampsize) > 1
    if ((!Stratify) && sampsize > nrow(x)) stop("sampsize too large")
    if (Stratify && (!classRF)) stop("sampsize should be of length one")
    if (classRF) {
      if (Stratify) {
        if (missing(strata)) strata <- y
        if (!is.factor(strata)) strata <- as.factor(strata)
        nsum <- sum(sampsize)
        if (length(sampsize) > nlevels(strata)) stop("sampsize has too many elements.")
        if (any(sampsize <= 0) || nsum == 0) stop("Bad sampsize specification")
        
        ## If sampsize has names, match to class labels.
        if (!is.null(names(sampsize))) { sampsize <- sampsize[levels(strata)] }
        if (any(sampsize > table(strata))) stop("sampsize can not be larger than class frequency")
      } else {
        nsum <- sampsize
      }
      nrnodes <- 2 * trunc(nsum / nodesize) + 1
    } else {
      ## For regression trees, need to do this to get maximal trees.
      ## disamakan dengan randomForest terpasang agar ukuran pohon tidak terpotong
      nrnodes <- 2 * sampsize + 1
    }
    
    if (!is.null(maxnodes)) {
      ## convert # of terminal nodes to total # of nodes
      maxnodes <- 2 * maxnodes - 1
      if (maxnodes > nrnodes) warning("maxnodes exceeds its max value.")
      nrnodes <- min(c(nrnodes, max(c(maxnodes, 1))))
    }
    
    ## Compiled code expects variables in rows and observations in columns.
    x <- t(x)
    storage.mode(x) <- "double"
    
    if (testdat) {
      xtest <- t(xtest)
      storage.mode(xtest) <- "double"
      
      if (is.null(ytest)) {
        ytest <- labelts <- 0
      } else {
        labelts <- TRUE
      }
    } else {
      xtest <- double(1)
      ytest <- double(1)
      ntest <- 1
      labelts <- FALSE
    }
    
    nt <- if (keep.forest) ntree else 1
    
    if (classRF) {
      cwt <- classwt
      threshold <- cutoff
      error.test <- if (labelts) double((nclass+1) * ntree) else double(1)
      
      rfout <- .C("classRF", PACKAGE = dll,
                  x = x,
                  xdim = as.integer(c(p, n)),
                  y = as.integer(y),
                  nclass = as.integer(nclass),
                  ncat = as.integer(ncat),
                  maxcat = as.integer(maxcat),
                  sampsize = as.integer(sampsize),
                  strata = if (Stratify) as.integer(strata) else integer(1),
                  Options = as.integer(c(addclass,
                                         importance,
                                         localImp,
                                         proximity,
                                         oob.prox,
                                         do.trace,
                                         keep.forest,
                                         replace,
                                         Stratify,
                                         keep.inbag)),
                  ntree = as.integer(ntree),
                  mtry = as.integer(mtry),
                  ipi = as.integer(ipi),
                  classwt = as.double(cwt),
                  cutoff = as.double(threshold),
                  nodesize = as.integer(nodesize),
                  outcl = integer(nsample),
                  counttr = integer(nclass * nsample),
                  prox = prox,
                  impout = impout,
                  impSD = impSD,
                  impmat = impmat,
                  nrnodes = as.integer(nrnodes),
                  ndbigtree = integer(ntree),
                  nodestatus = integer(nt * nrnodes),
                  bestvar = integer(nt * nrnodes),
                  treemap = integer(nt * 2 * nrnodes),
                  nodepred = integer(nt * nrnodes),
                  xbestsplit = double(nt * nrnodes),
                  errtr = double((nclass+1) * ntree),
                  testdat = as.integer(testdat),
                  xts = as.double(xtest),
                  clts = as.integer(ytest),
                  nts = as.integer(ntest),
                  countts = double(nclass * ntest),
                  outclts = as.integer(numeric(ntest)),
                  labelts = as.integer(labelts),
                  proxts = proxts,
                  errts = error.test,
                  inbag = if (keep.inbag) matrix(integer(n * ntree), n) else integer(n),
                  DUP=FALSE)[-1]
      
      if (keep.forest) {
        ## deal with the random forest outputs
        max.nodes <- max(rfout$ndbigtree)
        treemap <- aperm(array(rfout$treemap, dim = c(2, nrnodes, ntree)), c(2, 1, 3))[1:max.nodes, , , drop=FALSE]
      }
      
      if (!addclass) {
        ## Turn the predicted class into a factor like y.
        out.class <- factor(rfout$outcl, levels=1:nclass, labels=levels(y))
        names(out.class) <- x.row.names
        con <- table(observed = y, predicted = out.class)[levels(y), levels(y)]
        con <- cbind(con, class.error = 1 - diag(con)/rowSums(con))
      }
      
      out.votes <- t(matrix(rfout$counttr, nclass, nsample))[1:n, ]
      oob.times <- rowSums(out.votes)
      if (norm.votes) out.votes <- t(apply(out.votes, 1, function(x) x/sum(x)))
      dimnames(out.votes) <- list(x.row.names, levels(y))
      class(out.votes) <- c(class(out.votes), "votes")
      
      if (testdat) {
        out.class.ts <- factor(rfout$outclts, levels=1:nclass, labels=levels(y))
        names(out.class.ts) <- xts.row.names
        out.votes.ts <- t(matrix(rfout$countts, nclass, ntest))
        dimnames(out.votes.ts) <- list(xts.row.names, levels(y))
        if (norm.votes) out.votes.ts <- t(apply(out.votes.ts, 1, function(x) x/sum(x)))
        class(out.votes.ts) <- c(class(out.votes.ts), "votes")
        if (labelts) {
          testcon <- table(observed = ytest, predicted = out.class.ts)[levels(y), levels(y)]
          testcon <- cbind(testcon, class.error = 1 - diag(testcon)/rowSums(testcon))
        }
      }
      cl <- match.call()
      cl[[1]] <- as.name("randomForest")
      out <- list(call = cl,
                  type = if (addclass) "unsupervised" else "classification",
                  predicted = if (addclass) NULL else out.class,
                  err.rate = if (addclass) NULL else t(matrix(rfout$errtr, nclass+1, ntree, dimnames=list(c("OOB", levels(y)), NULL))),
                  confusion = if (addclass) NULL else con,
                  votes = out.votes,
                  oob.times = oob.times,
                  classes = levels(y),
                  importance = if (importance) matrix(rfout$impout, p, nclass+2, dimnames = list(x.col.names, c(levels(y), "MeanDecreaseAccuracy", "MeanDecreaseGini")))
                  else matrix(rfout$impout, ncol=1, dimnames=list(x.col.names, "MeanDecreaseGini")),
                  importanceSD = if (importance) matrix(rfout$impSD, p, nclass + 1, dimnames = list(x.col.names, c(levels(y), "MeanDecreaseAccuracy")))
                  else NULL,
                  localImportance = if (localImp) matrix(rfout$impmat, p, n, dimnames = list(x.col.names,x.row.names)) else NULL,
                  proximity = if (proximity) matrix(rfout$prox, n, n, dimnames = list(x.row.names, x.row.names)) else NULL,
                  ntree = ntree,
                  mtry = mtry,
                  forest = if (!keep.forest) NULL else {
                    list(ndbigtree = rfout$ndbigtree,
                         nodestatus = matrix(rfout$nodestatus, ncol = ntree)[1:max.nodes,, drop=FALSE],
                         bestvar = matrix(rfout$bestvar, ncol = ntree)[1:max.nodes,, drop=FALSE],
                         treemap = treemap,
                         nodepred = matrix(rfout$nodepred, ncol = ntree)[1:max.nodes,, drop=FALSE],
                         xbestsplit = matrix(rfout$xbestsplit, ncol = ntree)[1:max.nodes,, drop=FALSE],
                         pid = rfout$classwt, cutoff=cutoff, ncat=ncat,
                         maxcat = maxcat,
                         nrnodes = max.nodes, ntree = ntree,
                         nclass = nclass, xlevels=xlevels)
                  },
                  y = if (addclass) NULL else y,
                  test = if(!testdat) NULL else list( predicted = out.class.ts,
                                                      err.rate = if (labelts) t(matrix(rfout$errts, nclass+1,
                                                                                       ntree,
                                                                                       dimnames=list(c("Test", levels(y)), NULL))) else NULL,
                                                      confusion = if (labelts) testcon else NULL,
                                                      votes = out.votes.ts,
                                                      proximity = if(proximity) matrix(rfout$proxts, nrow=ntest,
                                                                                       dimnames = list(xts.row.names, c(xts.row.names,
                                                                                                                        x.row.names))) else NULL),
                  inbag = if (keep.inbag) matrix(rfout$inbag, nrow=nrow(rfout$inbag), 
                                                 dimnames=list(x.row.names, NULL)) else NULL)
    } else {
      ymean <- mean(y)
      y <- y - ymean
      ytest <- ytest - ymean
      rfout <- .C("regRF", PACKAGE = dll,
                  x,
                  as.double(y),
                  as.integer(c(n, p)),
                  as.integer(sampsize),
                  as.integer(nodesize),
                  as.integer(nrnodes),
                  as.integer(ntree),
                  as.integer(mtry),
                  as.integer(c(importance, localImp, nPerm)),
                  as.integer(ncat),
                  as.integer(maxcat),
                  as.integer(do.trace),
                  as.integer(proximity),
                  as.integer(oob.prox),
                  as.integer(corr.bias),
                  ypred = double(n),
                  impout = impout,
                  impmat = impmat,
                  impSD = impSD,
                  prox = prox,
                  ndbigtree = integer(ntree),
                  nodestatus = matrix(integer(nrnodes * nt), ncol=nt),
                  leftDaughter = matrix(integer(nrnodes * nt), ncol=nt),
                  rightDaughter = matrix(integer(nrnodes * nt), ncol=nt),
                  nodepred = matrix(double(nrnodes * nt), ncol=nt),
                  bestvar = matrix(integer(nrnodes * nt), ncol=nt),
                  xbestsplit = matrix(double(nrnodes * nt), ncol=nt),
                  mse = double(ntree),
                  keep = as.integer(c(keep.forest, keep.inbag)),
                  replace = as.integer(replace),
                  testdat = as.integer(testdat),
                  xts = xtest,
                  ntest = as.integer(ntest),
                  yts = as.double(ytest),
                  labelts = as.integer(labelts),
                  ytestpred = double(ntest),
                  proxts = proxts,
                  msets = double(if (labelts) ntree else 1),
                  coef = double(2),
                  oob.times = integer(n),
                  inbag = if (keep.inbag) matrix(integer(n * ntree), n) else integer(1),
                  
                  DUP=FALSE)[c(16:28, 36:41)]
      
      ## Format the forest component, if present.
      if (keep.forest) {
        max.nodes <- max(rfout$ndbigtree)
        rfout$nodestatus <- rfout$nodestatus[1:max.nodes, , drop=FALSE]
        rfout$bestvar <- rfout$bestvar[1:max.nodes, , drop=FALSE]
        rfout$nodepred <- rfout$nodepred[1:max.nodes, , drop=FALSE] + ymean
        rfout$xbestsplit <- rfout$xbestsplit[1:max.nodes, , drop=FALSE]
        rfout$leftDaughter <- rfout$leftDaughter[1:max.nodes, , drop=FALSE]
        rfout$rightDaughter <- rfout$rightDaughter[1:max.nodes, , drop=FALSE]
      }
      cl <- match.call()
      cl[[1]] <- as.name("randomForest")
      
      ## Make sure those obs. that have not been OOB get NA as prediction.
      ypred <- rfout$ypred
      if (any(rfout$oob.times < 1)) {
        ypred[rfout$oob.times == 0] <- NA
      }
      out <- list(call = cl,
                  type = "regression",
                  predicted = structure(ypred + ymean, names=x.row.names),
                  mse = rfout$mse,
                  rsq = 1 - rfout$mse / (var(y) * (n-1) / n),
                  oob.times = rfout$oob.times,
                  importance = if (importance) matrix(rfout$impout, p, 2, dimnames=list(x.col.names, c("%IncMSE","IncNodePurity"))) else
                    matrix(rfout$impout, ncol=1, dimnames=list(x.col.names, "IncNodePurity")),
                  importanceSD=if (importance) rfout$impSD else NULL,
                  localImportance = if (localImp) matrix(rfout$impmat, p, n, dimnames=list(x.col.names, x.row.names)) else NULL,
                  proximity = if (proximity) matrix(rfout$prox, n, n, dimnames = list(x.row.names, x.row.names)) else NULL,
                  ntree = ntree,
                  mtry = mtry,
                  forest = if (keep.forest)
                    c(rfout[c("ndbigtree", "nodestatus", "leftDaughter", "rightDaughter", "nodepred", "bestvar",
                              "xbestsplit")],
                      list(ncat = ncat), list(nrnodes=max.nodes),
                      list(ntree=ntree), list(xlevels=xlevels)) else NULL,
                  
                  coefs = if (corr.bias) rfout$coef else NULL,
                  y = y + ymean,
                  test = if(testdat) { list(predicted = structure(rfout$ytestpred + ymean, names=xts.row.names),
                                            mse = if(labelts) rfout$msets else NULL,
                                            rsq = if(labelts) 1 - rfout$msets / (var(ytest) * (n-1) / n) else NULL,
                                            proximity = if (proximity) matrix(rfout$proxts / ntree, nrow = ntest, dimnames = list(xts.row.names,                                                                                                               c(xts.row.names, x.row.names))) else NULL)
                  } else NULL,
                  inbag = if (keep.inbag) matrix(rfout$inbag, nrow(rfout$inbag), dimnames=list(x.row.names, NULL)) else NULL)
    }
    class(out) <- "randomForest"
    return(out)
  }


#### Code A2. Fungsi bantu

ringkas_hutan <- function(fit) {
  c(oob = mean(fit$oob.times),
    simpul = mean(colSums(fit$forest$nodestatus == -1)))
}

P <- 10
bangkit_x <- function(n) matrix(runif(n * P), n, P, dimnames = list(NULL, paste0("X", 1:P)))

f_sim <- function(x, fungsi) {
  switch(fungsi,
         linear   = 2 * x[, 1] + x[, 2] - x[, 3],
         friedman = 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + 5 * x[, 5],
         tangga   = 2 * (x[, 1] > 0.5) + (x[, 2] > 0.5) - 2 * (x[, 1] > 0.5) * (x[, 2] > 0.5),
         campuran = 2 * (x[, 1] > 0.5) + (x[, 2] > 0.5) - 2 * (x[, 1] > 0.5) * (x[, 2] > 0.5) +
                    2 * sin(pi * x[, 3] * x[, 4]) + 4 * (x[, 5] - 0.5)^2)
}

### Fungsi yang dilaporkan dan urutannya
URUT  <- c("linear", "tangga", "campuran")
UTAMA <- c("linear", "tangga", "campuran")

set.seed(2026)
VAR_F <- sapply(c(linear = "linear", friedman = "friedman", tangga = "tangga", campuran = "campuran"),
                function(f) var(f_sim(bangkit_x(1e5), f)))

bangkit <- function(n, fungsi, snr) {
  x <- bangkit_x(n)
  f <- f_sim(x, fungsi)
  list(x = x, f = f, y = f + rnorm(n, 0, sqrt(VAR_F[[fungsi]] / snr)))
}


#### Code A3. Bagian A: uji identitas DRF-Han dan RF

bagian_A <- function(K = 100, ntree = 100) {
  hasil <- vector("list", K)
  for (k in seq_len(K)) {
    set.seed(k)
    fungsi <- sample(c("linear", "friedman", "tangga"), 1)
    n <- sample(c(100, 500), 1)
    lat <- bangkit(n, fungsi, snr = 4)
    uji <- bangkit(500, fungsi, snr = 4)

    set.seed(1000 + k); rf  <- randomForest(lat$x, lat$y, ntree = ntree)
    set.seed(1000 + k); han <- DRF.default(lat$x, lat$y, ntree = ntree, dll = DLL_ASLI)
    set.seed(1000 + k); drf <- DRF.default(lat$x, lat$y, ntree = ntree, dll = DLL_REG)

    p_rf <- predict(rf, uji$x); p_han <- predict(han, uji$x); p_drf <- predict(drf, uji$x)
    hasil[[k]] <- data.frame(
      k = k, fungsi = fungsi, n = n,
      prediksi_identik = isTRUE(all.equal(p_rf, p_han, tolerance = 1e-12)),
      struktur_identik = identical(rf$forest$ndbigtree, han$forest$ndbigtree),
      oob_identik      = identical(rf$oob.times, han$oob.times),
      selisih_maks_han = max(abs(p_rf - p_han)),
      selisih_maks_drf = max(abs(p_rf - p_drf)),
      t(setNames(ringkas_hutan(rf),  c("oob_RF", "simpul_RF"))),
      t(setNames(ringkas_hutan(han), c("oob_Han", "simpul_Han"))),
      t(setNames(ringkas_hutan(drf), c("oob_DRFR", "simpul_DRFR"))))
  }
  do.call(rbind, hasil)
}

### Pembanding klasifikasi: mekanisme DRF aktif pada jalur klasifikasi
bagian_A_klasifikasi <- function(K = 20, ntree = 100) {
  do.call(rbind, lapply(seq_len(K), function(k) {
    set.seed(k)
    lat <- bangkit(500, "friedman", snr = 4)
    kelas <- factor(lat$y > median(lat$y))
    set.seed(2000 + k); rf  <- randomForest(lat$x, kelas, ntree = ntree)
    set.seed(2000 + k); han <- DRF.default(lat$x, kelas, ntree = ntree, dll = DLL_ASLI)
    data.frame(k = k,
               t(setNames(ringkas_hutan(rf),  c("oob_RF", "simpul_RF"))),
               t(setNames(ringkas_hutan(han), c("oob_Han", "simpul_Han"))))
  }))
}

K_A <- if (TAHAP == "penuh") c(100, 20) else c(5, 3)
if (TAHAP == "penuh" && file.exists(file.path(FOLDER, "A_identitas_regresi.csv"))) {
  A  <- read.csv(file.path(FOLDER, "A_identitas_regresi.csv"))
  AK <- read.csv(file.path(FOLDER, "A_klasifikasi.csv"))
} else {
  A  <- bagian_A(K_A[1])
  AK <- bagian_A_klasifikasi(K_A[2])
}
write.csv(A,  file.path(FOLDER, "A_identitas_regresi.csv"), row.names = FALSE)
write.csv(AK, file.path(FOLDER, "A_klasifikasi.csv"), row.names = FALSE)

ringkasan_A <- data.frame(
  ukuran = c("Prediksi DRF-Han = RF (%)", "Struktur hutan DRF-Han = RF (%)",
             "oob.times DRF-Han = RF (%)", "Rata-rata oob.times RF", "Rata-rata oob.times DRF-Han",
             "Rata-rata oob.times DRF-R", "Rata-rata simpul akhir RF", "Rata-rata simpul akhir DRF-Han",
             "Rata-rata simpul akhir DRF-R", "Selisih prediksi maks. DRF-R vs RF (rata-rata)",
             "Klasifikasi: oob.times RF", "Klasifikasi: oob.times DRF-Han"),
  nilai = c(100 * mean(A$prediksi_identik), 100 * mean(A$struktur_identik), 100 * mean(A$oob_identik),
            mean(A$oob_RF), mean(A$oob_Han), mean(A$oob_DRFR),
            mean(A$simpul_RF), mean(A$simpul_Han), mean(A$simpul_DRFR),
            mean(A$selisih_maks_drf), mean(AK$oob_RF), mean(AK$oob_Han)))
write.csv(ringkasan_A, file.path(FOLDER, "A_ringkasan.csv"), row.names = FALSE)
cat("\n===== BAGIAN A: VERIFIKASI KODE =====\n")
print(ringkasan_A, digits = 4, row.names = FALSE)


#### Code B1. Desain faktorial Bagian B

DESAIN_B <- expand.grid(fungsi = c("linear", "friedman", "tangga"), n = c(100, 500, 1000),
                        snr = c(1, 4, 10), nodesize = c("kecil", "besar"), stringsAsFactors = FALSE)
### fungsi campuran ditambahkan di belakang agar nomor kondisi 1-54 tidak berubah
DESAIN_B <- rbind(DESAIN_B, expand.grid(fungsi = "campuran", n = c(100, 500, 1000), snr = c(1, 4, 10),
                                        nodesize = c("kecil", "besar"), stringsAsFactors = FALSE))
DESAIN_B$ns <- ifelse(DESAIN_B$nodesize == "kecil", 5, ceiling(0.10 * DESAIN_B$n))
R_B   <- if (TAHAP == "penuh") 100 else 1
NTREE <- 500
MTRY  <- floor(P / 3)
N_UJI <- 1000
FOLDER_B <- file.path(FOLDER, if (TAHAP == "penuh") "B" else "B_uji_waktu")
dir.create(FOLDER_B, showWarnings = FALSE)
if (TAHAP != "penuh") unlink(list.files(FOLDER_B, full.names = TRUE))


#### Code B2. Satu ulangan dan satu kondisi

satu_ulangan_B <- function(kond, k, r) {
  set.seed(10000 * k + r)
  lat <- bangkit(kond$n, kond$fungsi, kond$snr)
  uji <- bangkit(N_UJI, kond$fungsi, kond$snr)
  s2  <- VAR_F[[kond$fungsi]] / kond$snr
  metode <- list(
    RF        = function() randomForest(lat$x, lat$y, ntree = NTREE, mtry = MTRY, nodesize = kond$ns),
    `DRF-Han` = function() DRF.default(lat$x, lat$y, ntree = NTREE, mtry = MTRY, nodesize = kond$ns, dll = DLL_ASLI),
    `DRF-R`   = function() DRF.default(lat$x, lat$y, ntree = NTREE, mtry = MTRY, nodesize = kond$ns, dll = DLL_REG))
  do.call(rbind, lapply(names(metode), function(m) {
    set.seed(20000 * k + r)
    t0 <- Sys.time()
    fit <- metode[[m]]()
    detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    p_uji <- predict(fit, uji$x)
    h <- ringkas_hutan(fit)
    data.frame(kond, k = k, r = r, metode = m,
               MSE_f = mean((uji$f - p_uji)^2),
               MSE_uji = mean((uji$y - p_uji)^2),
               rasio_latih = mean((lat$y - predict(fit, lat$x))^2) / s2,
               simpul = h[["simpul"]], oob = h[["oob"]], detik = detik)
  }))
}

kerjakan_kondisi <- function(k) {
  berkas <- file.path(FOLDER_B, sprintf("B_k%02d.rds", k))
  if (file.exists(berkas)) return(invisible(NULL))
  t0 <- Sys.time()
  hasil <- do.call(rbind, lapply(seq_len(R_B), function(r) satu_ulangan_B(DESAIN_B[k, ], k, r)))
  saveRDS(hasil, berkas)
  cat(sprintf("%s  kondisi %02d selesai (%.1f menit)\n", format(Sys.time(), "%d-%m %H:%M"), k,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))),
      file = file.path(FOLDER_B, "log.txt"), append = TRUE)
  invisible(NULL)
}


#### Code B3. Menjalankan simulasi (paralel)

sisa <- Filter(function(k) !file.exists(file.path(FOLDER_B, sprintf("B_k%02d.rds", k))),
               order(-DESAIN_B$n, DESAIN_B$nodesize == "besar"))
cat("\nBagian B:", length(sisa), "dari", nrow(DESAIN_B), "kondisi belum dikerjakan; log di",
    file.path(FOLDER_B, "log.txt"), "\n")
t_mulai <- Sys.time()

if (length(sisa) && TAHAP == "penuh" && N_INTI > 1) {
  cl <- makeCluster(N_INTI)
  clusterExport(cl, c("DRF_SRC", "DLL_ASLI", "DLL_REG"))
  clusterEvalQ(cl, {
    library(randomForest)
    for (lib in c("DRFasli.so", "DRFreg.so")) dyn.load(file.path(DRF_SRC, lib))
  })
  clusterExport(cl, c("DRF.default", "mylevels", "ringkas_hutan", "P", "bangkit_x", "f_sim", "VAR_F",
                      "bangkit", "DESAIN_B", "R_B", "NTREE", "MTRY", "N_UJI", "FOLDER_B",
                      "satu_ulangan_B", "kerjakan_kondisi"))
  invisible(parLapplyLB(cl, sisa, kerjakan_kondisi))
  stopCluster(cl)
} else {
  for (k in sisa) kerjakan_kondisi(k)
}
cat(sprintf("Bagian B selesai dalam %.1f menit\n",
            as.numeric(difftime(Sys.time(), t_mulai, units = "mins"))))

B <- do.call(rbind, lapply(list.files(FOLDER_B, "\\.rds$", full.names = TRUE), readRDS))
B <- B[B$fungsi %in% UTAMA, ]

if (TAHAP != "penuh") {
  w <- aggregate(detik ~ k, data = B, FUN = sum)
  jam_seq <- sum(w$detik) * 1.15 * 100 / 3600
  cat("\n===== PROYEKSI WAKTU TAHAP PENUH (R = 100) =====\n")
  cat(sprintf("Satu inti      : %.1f jam\n", jam_seq))
  cat(sprintf("Paralel 3 inti : %.1f - %.1f jam\n", jam_seq / 2.2, jam_seq / 1.6))
  print(aggregate(detik ~ n + nodesize + metode, data = B, FUN = mean), digits = 3, row.names = FALSE)
}


#### Code B4. Ringkasan, label underfitting, dan rasio

kunci <- c("fungsi", "n", "snr", "nodesize")
mcse <- function(v) sd(v) / sqrt(length(v))
ringkasan_B <- aggregate(cbind(MSE_f, MSE_uji, rasio_latih, simpul, oob, detik) ~
                           fungsi + n + snr + nodesize + metode, data = B, FUN = mean)
mcse_B <- aggregate(MSE_f ~ fungsi + n + snr + nodesize + metode, data = B, FUN = mcse)
names(mcse_B)[ncol(mcse_B)] <- "MCSE_MSE_f"
ringkasan_B <- merge(ringkasan_B, mcse_B)

### RF underfitting bila MSE_f(RF) / Var(f) > 0,10
label <- ringkasan_B[ringkasan_B$metode == "RF", c(kunci, "MSE_f")]
label$prop_tak_tertangkap <- label$MSE_f / VAR_F[label$fungsi]
label$underfitting <- ifelse(label$prop_tak_tertangkap > 0.10, "ya", "tidak")
label$MSE_f <- NULL

rasio_B <- merge(B[B$metode == "DRF-R", c(kunci, "r", "MSE_f")],
                 B[B$metode == "RF", c(kunci, "r", "MSE_f")],
                 by = c(kunci, "r"), suffixes = c("_DRFR", "_RF"))
rasio_B$rasio <- rasio_B$MSE_f_DRFR / rasio_B$MSE_f_RF
rasio_B <- merge(rasio_B, label)

ringkas_rasio <- do.call(data.frame, aggregate(
  rasio ~ fungsi + n + snr + nodesize + underfitting, data = rasio_B,
  FUN = function(v) c(rata2 = mean(v), MCSE = mcse(v), persen_DRFR_menang = 100 * mean(v < 1))))
per_label <- do.call(data.frame, aggregate(
  rasio ~ underfitting, data = rasio_B[rasio_B$fungsi %in% UTAMA, ],
  FUN = function(v) c(rata2 = mean(v), median = median(v), persen_DRFR_menang = 100 * mean(v < 1))))

write.csv(ringkasan_B, file.path(FOLDER_B, "B_ringkasan.csv"), row.names = FALSE)
write.csv(ringkas_rasio, file.path(FOLDER_B, "B_rasio_DRFR_RF.csv"), row.names = FALSE)
write.csv(per_label, file.path(FOLDER_B, "B_rasio_per_underfitting.csv"), row.names = FALSE)

cat("\n===== BAGIAN B: RINGKASAN KINERJA =====\n")
print(ringkasan_B[order(match(ringkasan_B$fungsi, URUT), ringkasan_B$snr, ringkasan_B$n, ringkasan_B$nodesize,
                        ringkasan_B$metode), ], digits = 4, row.names = FALSE)
cat("\n===== RASIO MSE_f DRF-R / RF PER KONDISI =====\n")
print(ringkas_rasio[order(match(ringkas_rasio$fungsi, URUT), ringkas_rasio$snr, ringkas_rasio$n), ],
      digits = 3, row.names = FALSE)
cat("\n===== RASIO MENURUT LABEL UNDERFITTING RF (linear, tangga, campuran) =====\n")
print(per_label, digits = 3, row.names = FALSE)


#### Code B5. ANOVA log(rasio) dan eta kuadrat

if (R_B > 1) {
  rasio_B[c("n", "snr")] <- lapply(rasio_B[c("n", "snr")], factor)
  tab <- summary(aov(log(rasio) ~ (fungsi + n + snr + nodesize)^2,
                     data = droplevels(rasio_B[rasio_B$fungsi %in% UTAMA, ])))[[1]]
  eta <- data.frame(sumber = trimws(rownames(tab)), db = tab$Df, JK = tab$`Sum Sq`,
                    eta2 = tab$`Sum Sq` / sum(tab$`Sum Sq`), p = tab$`Pr(>F)`)
  write.csv(eta, file.path(FOLDER_B, "B_anova_eta2.csv"), row.names = FALSE)
  cat("\n===== ANOVA log(rasio DRF-R/RF) (linear, tangga, campuran) =====\n")
  print(eta[order(-eta$eta2), ], digits = 3, row.names = FALSE)
}


#### Code C. Visualisasi

library(ggplot2)
WARNA <- c(RF = "#F2C12E", `DRF-Han` = "#A6D854", `DRF-R` = "#1F3A93")
B$metode    <- factor(B$metode, levels = names(WARNA))
B$fungsi    <- factor(B$fungsi, levels = URUT)
B$panel_snr <- factor(paste("SNR =", B$snr), levels = paste("SNR =", c(1, 4, 10)))
B$panel_ns  <- factor(paste("nodesize", B$nodesize), levels = c("nodesize kecil", "nodesize besar"))

gambar_mse <- function(d, tinggi, berkas) {
  g <- ggplot(d, aes(x = factor(n), y = MSE_f, fill = metode)) +
    geom_boxplot(outlier.size = 0.4) +
    facet_grid(fungsi + panel_snr ~ panel_ns, scales = "free_y") +
    scale_fill_manual(values = WARNA) +
    labs(x = "Ukuran sampel n", y = "MSE terhadap f", fill = "Metode") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(FOLDER_B, berkas), g, width = 10, height = tinggi, dpi = 300)
}
gambar_mse(droplevels(B[B$fungsi %in% UTAMA, ]), 14, "B_mse_f.png")

rr <- ringkas_rasio
rr$fungsi   <- factor(rr$fungsi, levels = URUT)
rr$nodesize <- factor(rr$nodesize, levels = c("kecil", "besar"))
g_rasio <- ggplot(rr, aes(x = n, y = rasio.rata2, colour = factor(snr), shape = underfitting)) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_line() + geom_point(size = 2.5) +
  facet_grid(fungsi ~ nodesize, labeller = labeller(nodesize = function(v) paste("nodesize", v))) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  labs(x = "Ukuran sampel n", y = "Rasio MSE_f DRF-R / RF", colour = "SNR",
       shape = "RF underfitting") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(FOLDER_B, "B_rasio.png"), g_rasio, width = 9, height = 10, dpi = 300)

g_simpul <- ggplot(droplevels(B[B$fungsi %in% UTAMA, ]), aes(x = factor(n), y = simpul, fill = metode)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_grid(fungsi ~ panel_ns, scales = "free_y") +
  scale_fill_manual(values = WARNA) +
  labs(x = "Ukuran sampel n", y = "Rata-rata simpul akhir per pohon", fill = "Metode") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(FOLDER_B, "B_simpul.png"), g_simpul, width = 10, height = 8, dpi = 300)

cat("\nHasil tersimpan di:", normalizePath(FOLDER), "\n")
