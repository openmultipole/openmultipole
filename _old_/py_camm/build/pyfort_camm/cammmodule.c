#ifdef __CPLUSPLUS__
extern "C" {
#endif
#include "Python.h"
#include "Numeric/arrayobject.h"
 
static PyObject *ErrorObject;

static int array_really_contiguous(PyArrayObject *ap) {
      int sd;
      int i;

      sd = ap->descr->elsize;
      for (i = ap->nd-1; i >= 0; --i) {
              if (ap->dimensions[i] == 0) return 1; /* contiguous by definition */
              if (ap->strides[i] != sd) return 0;
              sd *= ap->dimensions[i];
      }
      return 1;
}

struct fcomplex {
    float r;
    float i;
    };
typedef struct fcomplex Py_complex_float;
#define TRANSPOSE_OPTION 1
#define MIRROR_OPTION 2
#define get_fortran_dim(v,n) v->dimensions[(n)-1]

/* 
    Built by PyFort for g77 compiler.
*/

static int default_option = TRANSPOSE_OPTION;
static PyObject*
set_pyfort_option (PyObject* unused, PyObject* args) {
    if(!PyArg_ParseTuple(args, "i", &default_option)) return NULL;
    Py_INCREF(Py_None);
    return Py_None;
}

static void
set_pyfort_error (char* routine, char* var, char* problem) {
    char buf[512];
    sprintf(buf, "%s, argument %s: %s", routine, var, problem);
    PyErr_SetString (ErrorObject, buf);
}

static void set_transposed_strides (PyArrayObject* ar)
{
    int m1, n1, itmp; 
    n1 = ar->nd; 
    if (n1 < 2) return;
    m1 = ar->strides[n1-1];   /* stride for one element */ 
    for(itmp=0; itmp < n1 ; itmp++) { 
        ar->strides[itmp] = m1; 
        m1 *= ar->dimensions[itmp]; 
    } 
    ar->flags &= ~CONTIGUOUS; 
}


static PyArrayObject*
transpose_array (char* rname, char* vname, PyArrayObject* ap) {
/* return transpose of ap, possibly not contiguous so as to avoid copy if we
   are transposing a previously transposed contiguous array
   This means with the transpose option on the output of one call might
   not need any copying if used as input to another call. I.e., Fortran 
   arrays stay in row-major order.
*/
    int i, n;
    PyArrayObject *ret;
    n  = ap->nd;

    /* this allocates memory for dimensions and strides (but fills them
           incorrectly), sets up descr, and points data at ap->data. */
    ret = (PyArrayObject *)PyArray_FromDimsAndData(n, ap->dimensions,
                                                    ap->descr->type_num,
                                                    ap->data);
    if (!ret) {
        set_pyfort_error (rname, vname, "Could not create descriptors for transpose.");
        return NULL;
    }
       
    /* point at true owner of memory: */
    ret->base = (PyObject *)ap;
    Py_INCREF(ap);
    for(i=0; i<n; i++) {
        ret->dimensions[i] = ap->dimensions[n - i - 1];
        ret->strides[i] = ap->strides[n - i - 1];
    }
    if (array_really_contiguous(ret)) {
        ret->flags |= CONTIGUOUS;
    } else {
        ret->flags &= ~CONTIGUOUS;
    }
    return ret;
}

static PyArrayObject* make_contiguous(char* rname, char* vname, PyArrayObject* ap)
{
/* return an owned ref to a contiguous version of ap */
    PyArrayObject* result;
    if (ap->flags & CONTIGUOUS) {
        Py_INCREF (ap);
        return ap;
    } else {
        result = (PyArrayObject *) PyArray_ContiguousFromObject(
			(PyObject*) ap, ap->descr->type_num, 0, 0);
        if(!result) set_pyfort_error(rname, vname, "Failed making object contiguous.");
        return result;
    }
}

static int do_size_check (char* rname, char* vname, PyArrayObject *av, int rank,  int extents[], int mirror)
{
    int size1;
    int i, j;
    char buf[512];

    size1 = av->nd;
    
    if( size1 == rank) {
        for(i=0; i < rank; ++i) {
            /* no checking on last dimension of expected size 1 */
            if (i == size1-1) {
               if (extents[i] == 1) break;
            }
            j = mirror ? size1 - 1 - i : i;
            if(av->dimensions[j] != extents[i]) 
            {
               sprintf(buf, "Incorrect extent in dimension %d (%d expected %d)",
                       i+1, av->dimensions[j], extents[i]);
               set_pyfort_error(rname, vname, buf);
               return 0;
            }
        } 
    } else {
        if (rank != 1 || 
            size1 > 0 ||
            extents[0] != 1) 
        {    
           sprintf(buf, "Incorrect rank (%d expected %d)",
                       size1, rank);
           set_pyfort_error(rname, vname, buf);
           return 0;
        }
    }
    return 1; /* size ok */
}

static PyArrayObject*
do_array_in (char* rname, char* vname, PyObject *v, 
    enum PyArray_TYPES python_array_type)
{
    PyArrayObject* av;
    PyArrayObject* t;

    if(!PyArray_Check (v)) {
        t = (PyArrayObject *) PyArray_ContiguousFromObject(v, PyArray_NOTYPE, 0, 0);
        if (!t) {
            set_pyfort_error(rname, vname, "Argument cannot be converted to needed array.");
            goto err;
        }
    } else {
        t = (PyArrayObject*) v;
        Py_INCREF((PyObject*) t);
    }
    if (t->descr->type_num != python_array_type) {
        av = (PyArrayObject*) PyArray_Cast (t, python_array_type);
        Py_DECREF((PyObject*) t);
        t = av;
        if (!t) {
            set_pyfort_error(rname, vname, "Argument cannot be cast to needed type.");
            goto err;
        }
    } 
    return t;

err:
   return (PyArrayObject*) 0;
}

static PyArrayObject*
do_array_inout (char* rname, char* vname, PyObject *v, 
    enum PyArray_TYPES python_array_type)
{
    PyArrayObject* av;

   if (!PyArray_Check (v)) {
        set_pyfort_error(rname, vname, "Argument intent(inout) must be an array.");
        goto err;
   }
   av = (PyArrayObject*) v;
   if (av->descr->type_num != python_array_type) {
        set_pyfort_error(rname, vname, "Argument intent(inout) must be of correct type.");
        goto err;
   }
   if (!(av->flags & CONTIGUOUS))  {
       set_pyfort_error(rname, vname, "Argument intent(inout) must be contiguous.");
       goto err;
   }
   Py_INCREF(av);
   return av;
err:
   return (PyArrayObject*) 0;
}

static PyArrayObject*
do_array_create (char* rname, char* vname, enum PyArray_TYPES python_array_type, 
    int rank, int extents[], int mirror)
{
    PyArrayObject* av;
    int i, dims[7];
    if (rank > 7) {
        set_pyfort_error(rname, vname, "Too many dimensions -- limit is 7.");
        goto err;
    }
    if(mirror) {
        for(i=0; i < rank; ++i) dims[i] = extents[rank-1-i];
    } else {
        for(i=0; i < rank; ++i) dims[i] = extents[i];
    }
    av = (PyArrayObject*) PyArray_FromDims(rank, dims, python_array_type);
    if (!av) {
        set_pyfort_error(rname, vname, "Could not create array -- too big?");
        goto err;
    }
    return av;
err:
    return (PyArrayObject*) 0;
}
/* Methods */

/* epchrg */
static char camm_epchrg__doc__[] =
"epchrg(points, atoms, charges, rot_points, tr_points,\n"
"       rot_atoms, tr_atoms) -> ep\n"
"\n"
"Returns an array of len(points) containg the electrostatic potential\n"
"generated by atom-centered charges on the grid of points. Arrays points\n"
"and atoms are expected to have the coordinates along the second axis.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void epchrg_(double* PNT, double* ATM, double* CHRG, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, long* NPT, long* NAT);

static PyObject*
camm_epchrg (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOO|i", &PNT, &ATM, &CHRG, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("epchrg", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("epchrg", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("epchrg", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("epchrg", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("epchrg", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("epchrg", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("epchrg", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    if (!do_size_check ("epchrg", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("epchrg", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("epchrg", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("epchrg", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("epchrg", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("epchrg", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("epchrg", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("epchrg", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("epchrg", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("epchrg", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("epchrg", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("epchrg", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("epchrg", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("epchrg", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("epchrg", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("epchrg", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("epchrg", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("epchrg", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("epchrg", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("epchrg", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("epchrg", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("epchrg", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    epchrg_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("O",rEP);

    Py_XDECREF(rEP);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    return NULL;
} 
/* end of wrapper for epchrg */

/* epdip */
static char camm_epdip__doc__[] =
"epdip(points, atoms, charges, dipoles, rot_points, tr_points,\n"
"      rot_atoms, tr_atoms) -> ep\n"
"\n"
"Returns an array of len(points) containg the electrostatic potential\n"
"generated by atom-centered charges and dipoles on the grid of points.\n"
"Arrays points, atoms and dipoles are expected to have the coordinates\n"
"along the second axis.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void epdip_(double* PNT, double* ATM, double* CHRG, double* DIP, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, long* NPT, long* NAT);

static PyObject*
camm_epdip (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("epdip", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("epdip", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("epdip", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("epdip", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("epdip", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("epdip", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("epdip", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("epdip", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    if (!do_size_check ("epdip", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("epdip", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("epdip", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("epdip", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("epdip", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("epdip", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("epdip", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("epdip", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("epdip", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("epdip", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("epdip", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("epdip", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("epdip", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("epdip", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("epdip", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("epdip", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("epdip", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("epdip", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("epdip", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("epdip", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("epdip", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("epdip", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("epdip", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("epdip", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("epdip", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    epdip_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("O",rEP);

    Py_XDECREF(rEP);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    return NULL;
} 
/* end of wrapper for epdip */

/* epquad */
static char camm_epquad__doc__[] =
"epquad(points, atoms, charges, dipoles, quadrupoles,\n"
"       rot_points, tr_points, rot_atoms, tr_atoms) -> ep\n"
"\n"
"Returns an array of len(points) containg the electrostatic potential\n"
"generated by atom-centered charges, dipoles and quadrupoles on the\n"
"grid of points. Arrays points, atoms and dipoles are expected to have\n"
"the coordinates along the second axis. The quadrupoles shape should\n"
"be (len(atoms), 6) and they are expected in order XX,YY,ZZ,XY,XZ,YZ.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void epquad_(double* PNT, double* ATM, double* CHRG, double* DIP, double* QA, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, long* NPT, long* NAT);

static PyObject*
camm_epquad (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* QA;
    PyArrayObject* aQA;
    int eQA[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aQA = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &QA, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("epquad", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("epquad", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("epquad", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("epquad", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aQA = do_array_in ("epquad", "QA", QA, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("epquad", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("epquad", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("epquad", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("epquad", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eQA[0] = NAT;
    eQA[1] = 6;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    if (!do_size_check ("epquad", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("epquad", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("epquad", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("epquad", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("epquad", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("epquad", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("epquad", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("epquad", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("epquad", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("epquad", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("epquad", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("epquad", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("epquad", "QA", aQA, 2, eQA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQA->nd > 1)) {
        pyarray_value = aQA;
        aQA = transpose_array ("epquad", "QA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQA) goto err;
    }
    pyarray_value = aQA;
    aQA = make_contiguous ("epquad", "QA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQA) goto err;
    if (!do_size_check ("epquad", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("epquad", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("epquad", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("epquad", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("epquad", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("epquad", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("epquad", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("epquad", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("epquad", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("epquad", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("epquad", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("epquad", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("epquad", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    epquad_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aQA->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("O",rEP);

    Py_XDECREF(rEP);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    return NULL;
} 
/* end of wrapper for epquad */

/* epoct */
static char camm_epoct__doc__[] =
"epoct(points, atoms, charges, dipoles, quadrupoles, octupoles,\n"
"      rot_points, tr_points, rot_atoms, tr_atoms) -> ep\n"
"\n"
"Returns an array of len(points) containg the electrostatic potential\n"
"generated by atom-centered charges, dipoles, quadrupoles and\n"
"octupoles, on the grid of points. Arrays points, atoms and dipoles\n"
"are expected to have the coordinates along the second axis.\n"
"The quadrupoles shape should be (len(atoms), 6) and they are expected\n"
"in order XX,YY,ZZ,XY,XZ,YZ. The octupole array should have the shape\n"
"of (len(atoms), 10) and the octupoles ordered XXX,YYY,ZZZ,XYY,XXY,XXZ,\n"
"XZZ,YZZ,YYZ,XYZ along the second axis.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void epoct_(double* PNT, double* ATM, double* CHRG, double* DIP, double* QA, double* OCT, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, long* NPT, long* NAT);

static PyObject*
camm_epoct (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* QA;
    PyArrayObject* aQA;
    int eQA[2];
    PyObject* OCT;
    PyArrayObject* aOCT;
    int eOCT[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aQA = (PyArrayObject*) 0;
    aOCT = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &QA, &OCT, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("epoct", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("epoct", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("epoct", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("epoct", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aQA = do_array_in ("epoct", "QA", QA, PyArray_DOUBLE))) goto err;
    if (!(aOCT = do_array_in ("epoct", "OCT", OCT, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("epoct", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("epoct", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("epoct", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("epoct", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eQA[0] = NAT;
    eQA[1] = 6;
    eOCT[0] = NAT;
    eOCT[1] = 10;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    if (!do_size_check ("epoct", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("epoct", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("epoct", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("epoct", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("epoct", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("epoct", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("epoct", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("epoct", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("epoct", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("epoct", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("epoct", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("epoct", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("epoct", "QA", aQA, 2, eQA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQA->nd > 1)) {
        pyarray_value = aQA;
        aQA = transpose_array ("epoct", "QA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQA) goto err;
    }
    pyarray_value = aQA;
    aQA = make_contiguous ("epoct", "QA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQA) goto err;
    if (!do_size_check ("epoct", "OCT", aOCT, 2, eOCT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aOCT->nd > 1)) {
        pyarray_value = aOCT;
        aOCT = transpose_array ("epoct", "OCT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aOCT) goto err;
    }
    pyarray_value = aOCT;
    aOCT = make_contiguous ("epoct", "OCT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aOCT) goto err;
    if (!do_size_check ("epoct", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("epoct", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("epoct", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("epoct", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("epoct", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("epoct", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("epoct", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("epoct", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("epoct", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("epoct", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("epoct", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("epoct", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("epoct", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    epoct_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aQA->data), 
        (double*) (aOCT->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aOCT);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("O",rEP);

    Py_XDECREF(rEP);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aOCT);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    return NULL;
} 
/* end of wrapper for epoct */

/* efchrg */
static char camm_efchrg__doc__[] =
"efchrg(points, atoms, charges, rot_points, tr_points,\n"
"       rot_atoms, tr_atoms) -> (ep, ef)\n"
"\n"
"Returns two arrays of len(points) containing the electrostatic potential\n"
"values and electric field vectors, which are generated by atom-centered\n"
"charges on the grid of points. Arrays points and atoms are expected\n"
"to have the coordinates along the second axis, and the shape of ef\n"
"is the same as of points.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void efchrg_(double* PNT, double* ATM, double* CHRG, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, double* EF, long* NPT, long* NAT);

static PyObject*
camm_efchrg (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    PyArrayObject* aEF;
    PyObject* rEF;
    int eEF[2];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    aEF = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOO|i", &PNT, &ATM, &CHRG, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("efchrg", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("efchrg", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("efchrg", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("efchrg", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("efchrg", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("efchrg", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("efchrg", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    eEF[0] = NPT;
    eEF[1] = 3;
    if (!do_size_check ("efchrg", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("efchrg", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("efchrg", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("efchrg", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("efchrg", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("efchrg", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("efchrg", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("efchrg", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("efchrg", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("efchrg", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("efchrg", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("efchrg", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("efchrg", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("efchrg", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("efchrg", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("efchrg", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("efchrg", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("efchrg", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("efchrg", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("efchrg", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("efchrg", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("efchrg", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    if (!(aEF = do_array_create ("efchrg", "EF", PyArray_DOUBLE, 2, eEF, keyoption&MIRROR_OPTION))) goto err;
    efchrg_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        (double*) (aEF->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEF);
    rEF = PyArray_Return(aEF);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("OO",rEP, rEF);

    Py_XDECREF(rEP);
    Py_XDECREF(rEF);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    Py_XDECREF((PyObject*) aEF);
    return NULL;
} 
/* end of wrapper for efchrg */

/* efdip */
static char camm_efdip__doc__[] =
"efdip(points, atoms, charges, dipoles, rot_points, tr_points,\n"
"       rot_atoms, tr_atoms) -> (ep, ef)\n"
"\n"
"Returns two arrays of len(points) containg the electrostatic potential\n"
"values and electric field vectors, which are generated by atom-centered\n"
"charges and dipoles, on the grid of points.\n"
"Arrays points, atoms and dipoles are expected to have the coordinates\n"
"along the second axis. The returned ef array has the same shape as\n"
"points.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void efdip_(double* PNT, double* ATM, double* CHRG, double* DIP, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, double* EF, long* NPT, long* NAT);

static PyObject*
camm_efdip (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    PyArrayObject* aEF;
    PyObject* rEF;
    int eEF[2];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    aEF = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("efdip", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("efdip", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("efdip", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("efdip", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("efdip", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("efdip", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("efdip", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("efdip", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    eEF[0] = NPT;
    eEF[1] = 3;
    if (!do_size_check ("efdip", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("efdip", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("efdip", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("efdip", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("efdip", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("efdip", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("efdip", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("efdip", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("efdip", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("efdip", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("efdip", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("efdip", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("efdip", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("efdip", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("efdip", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("efdip", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("efdip", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("efdip", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("efdip", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("efdip", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("efdip", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("efdip", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("efdip", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("efdip", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("efdip", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    if (!(aEF = do_array_create ("efdip", "EF", PyArray_DOUBLE, 2, eEF, keyoption&MIRROR_OPTION))) goto err;
    efdip_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        (double*) (aEF->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEF);
    rEF = PyArray_Return(aEF);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("OO",rEP, rEF);

    Py_XDECREF(rEP);
    Py_XDECREF(rEF);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    Py_XDECREF((PyObject*) aEF);
    return NULL;
} 
/* end of wrapper for efdip */

/* efquad */
static char camm_efquad__doc__[] =
"efquad(points, atoms, charges, dipoles, quadrupoles,\n"
"       rot_points, tr_points, rot_atoms, tr_atoms) -> (ep, ef)\n"
"\n"
"Returns two arrays of len(points) containg the electrostatic potential\n"
"values and electric field vectors, which are generated by atom-centered\n"
"charges, dipoles and quadrupoles, on the grid of points.\n"
"Arrays points, atoms and dipoles are expected to have the coordinates\n"
"along the second axis. The quadrupoles shape should be (len(atoms), 6)\n"
"and they are expected in order XX,YY,ZZ,XY,XZ,YZ. The returned ef array\n"
"has the same shape as points.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void efquad_(double* PNT, double* ATM, double* CHRG, double* DIP, double* QA, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, double* EF, long* NPT, long* NAT);

static PyObject*
camm_efquad (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* QA;
    PyArrayObject* aQA;
    int eQA[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    PyArrayObject* aEF;
    PyObject* rEF;
    int eEF[2];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aQA = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    aEF = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &QA, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("efquad", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("efquad", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("efquad", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("efquad", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aQA = do_array_in ("efquad", "QA", QA, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("efquad", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("efquad", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("efquad", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("efquad", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eQA[0] = NAT;
    eQA[1] = 6;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    eEF[0] = NPT;
    eEF[1] = 3;
    if (!do_size_check ("efquad", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("efquad", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("efquad", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("efquad", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("efquad", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("efquad", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("efquad", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("efquad", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("efquad", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("efquad", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("efquad", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("efquad", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("efquad", "QA", aQA, 2, eQA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQA->nd > 1)) {
        pyarray_value = aQA;
        aQA = transpose_array ("efquad", "QA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQA) goto err;
    }
    pyarray_value = aQA;
    aQA = make_contiguous ("efquad", "QA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQA) goto err;
    if (!do_size_check ("efquad", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("efquad", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("efquad", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("efquad", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("efquad", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("efquad", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("efquad", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("efquad", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("efquad", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("efquad", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("efquad", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("efquad", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("efquad", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    if (!(aEF = do_array_create ("efquad", "EF", PyArray_DOUBLE, 2, eEF, keyoption&MIRROR_OPTION))) goto err;
    efquad_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aQA->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        (double*) (aEF->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEF);
    rEF = PyArray_Return(aEF);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("OO",rEP, rEF);

    Py_XDECREF(rEP);
    Py_XDECREF(rEF);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    Py_XDECREF((PyObject*) aEF);
    return NULL;
} 
/* end of wrapper for efquad */

/* efoct */
static char camm_efoct__doc__[] =
"efoct(points, atoms, charges, dipoles, quadrupoles, octupoles,\n"
"       rot_points, tr_points, rot_atoms, tr_atoms) -> (ep, ef)\n"
"\n"
"Arrays points, atoms and dipoles are expected to have the coordinates\n"
"along the second axis. The quadrupoles shape should be (len(atoms), 6)\n"
"and they are expected in order XX,YY,ZZ,XY,XZ,YZ. The octupole array\n"
"should have the shape of (len(atoms), 10) and the moment components\n"
"ordered XXX,YYY,ZZZ,XYY,XXY,XXZ,XZZ,YZZ,YYZ,XYZ along the second axis.\n"
"The returned ef array has the same shape as points.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern void efoct_(double* PNT, double* ATM, double* CHRG, double* DIP, double* QA, double* OCT, double* ROTP, double* TRP, double* ROTA, double* TRA, double* EP, double* EF, long* NPT, long* NAT);

static PyObject*
camm_efoct (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    PyArrayObject* pyarray_value;
    PyObject* PNT;
    PyArrayObject* aPNT;
    int ePNT[2];
    PyObject* ATM;
    PyArrayObject* aATM;
    int eATM[2];
    PyObject* CHRG;
    PyArrayObject* aCHRG;
    int eCHRG[1];
    PyObject* DIP;
    PyArrayObject* aDIP;
    int eDIP[2];
    PyObject* QA;
    PyArrayObject* aQA;
    int eQA[2];
    PyObject* OCT;
    PyArrayObject* aOCT;
    int eOCT[2];
    PyObject* ROTP;
    PyArrayObject* aROTP;
    int eROTP[2];
    PyObject* TRP;
    PyArrayObject* aTRP;
    int eTRP[1];
    PyObject* ROTA;
    PyArrayObject* aROTA;
    int eROTA[2];
    PyObject* TRA;
    PyArrayObject* aTRA;
    int eTRA[1];
    PyArrayObject* aEP;
    PyObject* rEP;
    int eEP[1];
    PyArrayObject* aEF;
    PyObject* rEF;
    int eEF[2];
    long NPT;
    long NAT;
    aPNT = (PyArrayObject*) 0;
    aATM = (PyArrayObject*) 0;
    aCHRG = (PyArrayObject*) 0;
    aDIP = (PyArrayObject*) 0;
    aQA = (PyArrayObject*) 0;
    aOCT = (PyArrayObject*) 0;
    aROTP = (PyArrayObject*) 0;
    aTRP = (PyArrayObject*) 0;
    aROTA = (PyArrayObject*) 0;
    aTRA = (PyArrayObject*) 0;
    aEP = (PyArrayObject*) 0;
    aEF = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOOO|i", &PNT, &ATM, &CHRG, &DIP, &QA, &OCT, &ROTP, &TRP, &ROTA, &TRA, &keyoption)) {
        return NULL;
    }
    if (!(aPNT = do_array_in ("efoct", "PNT", PNT, PyArray_DOUBLE))) goto err;
    if (!(aATM = do_array_in ("efoct", "ATM", ATM, PyArray_DOUBLE))) goto err;
    if (!(aCHRG = do_array_in ("efoct", "CHRG", CHRG, PyArray_DOUBLE))) goto err;
    if (!(aDIP = do_array_in ("efoct", "DIP", DIP, PyArray_DOUBLE))) goto err;
    if (!(aQA = do_array_in ("efoct", "QA", QA, PyArray_DOUBLE))) goto err;
    if (!(aOCT = do_array_in ("efoct", "OCT", OCT, PyArray_DOUBLE))) goto err;
    if (!(aROTP = do_array_in ("efoct", "ROTP", ROTP, PyArray_DOUBLE))) goto err;
    if (!(aTRP = do_array_in ("efoct", "TRP", TRP, PyArray_DOUBLE))) goto err;
    if (!(aROTA = do_array_in ("efoct", "ROTA", ROTA, PyArray_DOUBLE))) goto err;
    if (!(aTRA = do_array_in ("efoct", "TRA", TRA, PyArray_DOUBLE))) goto err;
    NPT = get_fortran_dim(aPNT, 1);
    NAT = get_fortran_dim(aATM, 1);
    ePNT[0] = NPT;
    ePNT[1] = 3;
    eATM[0] = NAT;
    eATM[1] = 3;
    eCHRG[0] = NAT;
    eDIP[0] = NAT;
    eDIP[1] = 3;
    eQA[0] = NAT;
    eQA[1] = 6;
    eOCT[0] = NAT;
    eOCT[1] = 10;
    eROTP[0] = 3;
    eROTP[1] = 3;
    eTRP[0] = 3;
    eROTA[0] = 3;
    eROTA[1] = 3;
    eTRA[0] = 3;
    eEP[0] = NPT;
    eEF[0] = NPT;
    eEF[1] = 3;
    if (!do_size_check ("efoct", "PNT", aPNT, 2, ePNT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aPNT->nd > 1)) {
        pyarray_value = aPNT;
        aPNT = transpose_array ("efoct", "PNT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aPNT) goto err;
    }
    pyarray_value = aPNT;
    aPNT = make_contiguous ("efoct", "PNT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aPNT) goto err;
    if (!do_size_check ("efoct", "ATM", aATM, 2, eATM, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aATM->nd > 1)) {
        pyarray_value = aATM;
        aATM = transpose_array ("efoct", "ATM", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aATM) goto err;
    }
    pyarray_value = aATM;
    aATM = make_contiguous ("efoct", "ATM", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aATM) goto err;
    if (!do_size_check ("efoct", "CHRG", aCHRG, 1, eCHRG, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHRG->nd > 1)) {
        pyarray_value = aCHRG;
        aCHRG = transpose_array ("efoct", "CHRG", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHRG) goto err;
    }
    pyarray_value = aCHRG;
    aCHRG = make_contiguous ("efoct", "CHRG", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHRG) goto err;
    if (!do_size_check ("efoct", "DIP", aDIP, 2, eDIP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP->nd > 1)) {
        pyarray_value = aDIP;
        aDIP = transpose_array ("efoct", "DIP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP) goto err;
    }
    pyarray_value = aDIP;
    aDIP = make_contiguous ("efoct", "DIP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP) goto err;
    if (!do_size_check ("efoct", "QA", aQA, 2, eQA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQA->nd > 1)) {
        pyarray_value = aQA;
        aQA = transpose_array ("efoct", "QA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQA) goto err;
    }
    pyarray_value = aQA;
    aQA = make_contiguous ("efoct", "QA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQA) goto err;
    if (!do_size_check ("efoct", "OCT", aOCT, 2, eOCT, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aOCT->nd > 1)) {
        pyarray_value = aOCT;
        aOCT = transpose_array ("efoct", "OCT", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aOCT) goto err;
    }
    pyarray_value = aOCT;
    aOCT = make_contiguous ("efoct", "OCT", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aOCT) goto err;
    if (!do_size_check ("efoct", "ROTP", aROTP, 2, eROTP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTP->nd > 1)) {
        pyarray_value = aROTP;
        aROTP = transpose_array ("efoct", "ROTP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTP) goto err;
    }
    pyarray_value = aROTP;
    aROTP = make_contiguous ("efoct", "ROTP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTP) goto err;
    if (!do_size_check ("efoct", "TRP", aTRP, 1, eTRP, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRP->nd > 1)) {
        pyarray_value = aTRP;
        aTRP = transpose_array ("efoct", "TRP", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRP) goto err;
    }
    pyarray_value = aTRP;
    aTRP = make_contiguous ("efoct", "TRP", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRP) goto err;
    if (!do_size_check ("efoct", "ROTA", aROTA, 2, eROTA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROTA->nd > 1)) {
        pyarray_value = aROTA;
        aROTA = transpose_array ("efoct", "ROTA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROTA) goto err;
    }
    pyarray_value = aROTA;
    aROTA = make_contiguous ("efoct", "ROTA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROTA) goto err;
    if (!do_size_check ("efoct", "TRA", aTRA, 1, eTRA, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTRA->nd > 1)) {
        pyarray_value = aTRA;
        aTRA = transpose_array ("efoct", "TRA", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTRA) goto err;
    }
    pyarray_value = aTRA;
    aTRA = make_contiguous ("efoct", "TRA", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTRA) goto err;
    if (!(aEP = do_array_create ("efoct", "EP", PyArray_DOUBLE, 1, eEP, keyoption&MIRROR_OPTION))) goto err;
    if (!(aEF = do_array_create ("efoct", "EF", PyArray_DOUBLE, 2, eEF, keyoption&MIRROR_OPTION))) goto err;
    efoct_((double*) (aPNT->data), 
        (double*) (aATM->data), 
        (double*) (aCHRG->data), 
        (double*) (aDIP->data), 
        (double*) (aQA->data), 
        (double*) (aOCT->data), 
        (double*) (aROTP->data), 
        (double*) (aTRP->data), 
        (double*) (aROTA->data), 
        (double*) (aTRA->data), 
        (double*) (aEP->data), 
        (double*) (aEF->data), 
        &NPT, 
        &NAT);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEP);
    rEP = PyArray_Return(aEP);
    if(!(keyoption&MIRROR_OPTION)) set_transposed_strides(aEF);
    rEF = PyArray_Return(aEF);
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aOCT);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);

    pyfort_result = Py_BuildValue("OO",rEP, rEF);

    Py_XDECREF(rEP);
    Py_XDECREF(rEF);
    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aPNT);
    Py_XDECREF((PyObject*) aATM);
    Py_XDECREF((PyObject*) aCHRG);
    Py_XDECREF((PyObject*) aDIP);
    Py_XDECREF((PyObject*) aQA);
    Py_XDECREF((PyObject*) aOCT);
    Py_XDECREF((PyObject*) aROTP);
    Py_XDECREF((PyObject*) aTRP);
    Py_XDECREF((PyObject*) aROTA);
    Py_XDECREF((PyObject*) aTRA);
    Py_XDECREF((PyObject*) aEP);
    Py_XDECREF((PyObject*) aEF);
    return NULL;
} 
/* end of wrapper for efoct */

/* energ0 */
static char camm_energ0__doc__[] =
"energ0(mol1,mol2,chg1,chg2,rot1,rot2,tr1,tr2) -> energy\n"
"\n"
"Calculates the zeroth order (charge-charge) energy between two\n"
"molecules mol1 and mol2, whose electric charge distribution is\n"
"approximated by charges (chg1, chg2). Coordinates arrays are expected\n"
"to have atom indices along the first axis, and coordinates along\n"
"the second. Charges should be provided in 1D arrays.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern double energ0_(double* MOL1, double* MOL2, long* NAT1, long* NAT2, double* CHG1, double* CHG2, double* ROT1, double* ROT2, double* TR1, double* TR2);

static PyObject*
camm_energ0 (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    double fortran_result;
    PyArrayObject* pyarray_value;
    PyObject* MOL1;
    PyArrayObject* aMOL1;
    int eMOL1[2];
    PyObject* MOL2;
    PyArrayObject* aMOL2;
    int eMOL2[2];
    long NAT1;
    long NAT2;
    PyObject* CHG1;
    PyArrayObject* aCHG1;
    int eCHG1[1];
    PyObject* CHG2;
    PyArrayObject* aCHG2;
    int eCHG2[1];
    PyObject* ROT1;
    PyArrayObject* aROT1;
    int eROT1[2];
    PyObject* ROT2;
    PyArrayObject* aROT2;
    int eROT2[2];
    PyObject* TR1;
    PyArrayObject* aTR1;
    int eTR1[1];
    PyObject* TR2;
    PyArrayObject* aTR2;
    int eTR2[1];
    aMOL1 = (PyArrayObject*) 0;
    aMOL2 = (PyArrayObject*) 0;
    aCHG1 = (PyArrayObject*) 0;
    aCHG2 = (PyArrayObject*) 0;
    aROT1 = (PyArrayObject*) 0;
    aROT2 = (PyArrayObject*) 0;
    aTR1 = (PyArrayObject*) 0;
    aTR2 = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOO|i", &MOL1, &MOL2, &CHG1, &CHG2, &ROT1, &ROT2, &TR1, &TR2, &keyoption)) {
        return NULL;
    }
    if (!(aMOL1 = do_array_in ("energ0", "MOL1", MOL1, PyArray_DOUBLE))) goto err;
    if (!(aMOL2 = do_array_in ("energ0", "MOL2", MOL2, PyArray_DOUBLE))) goto err;
    if (!(aCHG1 = do_array_in ("energ0", "CHG1", CHG1, PyArray_DOUBLE))) goto err;
    if (!(aCHG2 = do_array_in ("energ0", "CHG2", CHG2, PyArray_DOUBLE))) goto err;
    if (!(aROT1 = do_array_in ("energ0", "ROT1", ROT1, PyArray_DOUBLE))) goto err;
    if (!(aROT2 = do_array_in ("energ0", "ROT2", ROT2, PyArray_DOUBLE))) goto err;
    if (!(aTR1 = do_array_in ("energ0", "TR1", TR1, PyArray_DOUBLE))) goto err;
    if (!(aTR2 = do_array_in ("energ0", "TR2", TR2, PyArray_DOUBLE))) goto err;
    NAT1 = get_fortran_dim(aMOL1, 1);
    NAT2 = get_fortran_dim(aMOL2, 1);
    eMOL1[0] = NAT1;
    eMOL1[1] = 3;
    eMOL2[0] = NAT2;
    eMOL2[1] = 3;
    eCHG1[0] = NAT1;
    eCHG2[0] = NAT2;
    eROT1[0] = 3;
    eROT1[1] = 3;
    eROT2[0] = 3;
    eROT2[1] = 3;
    eTR1[0] = 3;
    eTR2[0] = 3;
    if (!do_size_check ("energ0", "MOL1", aMOL1, 2, eMOL1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL1->nd > 1)) {
        pyarray_value = aMOL1;
        aMOL1 = transpose_array ("energ0", "MOL1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL1) goto err;
    }
    pyarray_value = aMOL1;
    aMOL1 = make_contiguous ("energ0", "MOL1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL1) goto err;
    if (!do_size_check ("energ0", "MOL2", aMOL2, 2, eMOL2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL2->nd > 1)) {
        pyarray_value = aMOL2;
        aMOL2 = transpose_array ("energ0", "MOL2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL2) goto err;
    }
    pyarray_value = aMOL2;
    aMOL2 = make_contiguous ("energ0", "MOL2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL2) goto err;
    if (!do_size_check ("energ0", "CHG1", aCHG1, 1, eCHG1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG1->nd > 1)) {
        pyarray_value = aCHG1;
        aCHG1 = transpose_array ("energ0", "CHG1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG1) goto err;
    }
    pyarray_value = aCHG1;
    aCHG1 = make_contiguous ("energ0", "CHG1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG1) goto err;
    if (!do_size_check ("energ0", "CHG2", aCHG2, 1, eCHG2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG2->nd > 1)) {
        pyarray_value = aCHG2;
        aCHG2 = transpose_array ("energ0", "CHG2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG2) goto err;
    }
    pyarray_value = aCHG2;
    aCHG2 = make_contiguous ("energ0", "CHG2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG2) goto err;
    if (!do_size_check ("energ0", "ROT1", aROT1, 2, eROT1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT1->nd > 1)) {
        pyarray_value = aROT1;
        aROT1 = transpose_array ("energ0", "ROT1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT1) goto err;
    }
    pyarray_value = aROT1;
    aROT1 = make_contiguous ("energ0", "ROT1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT1) goto err;
    if (!do_size_check ("energ0", "ROT2", aROT2, 2, eROT2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT2->nd > 1)) {
        pyarray_value = aROT2;
        aROT2 = transpose_array ("energ0", "ROT2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT2) goto err;
    }
    pyarray_value = aROT2;
    aROT2 = make_contiguous ("energ0", "ROT2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT2) goto err;
    if (!do_size_check ("energ0", "TR1", aTR1, 1, eTR1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR1->nd > 1)) {
        pyarray_value = aTR1;
        aTR1 = transpose_array ("energ0", "TR1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR1) goto err;
    }
    pyarray_value = aTR1;
    aTR1 = make_contiguous ("energ0", "TR1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR1) goto err;
    if (!do_size_check ("energ0", "TR2", aTR2, 1, eTR2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR2->nd > 1)) {
        pyarray_value = aTR2;
        aTR2 = transpose_array ("energ0", "TR2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR2) goto err;
    }
    pyarray_value = aTR2;
    aTR2 = make_contiguous ("energ0", "TR2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR2) goto err;
    fortran_result = energ0_((double*) (aMOL1->data), 
        (double*) (aMOL2->data), 
        &NAT1, 
        &NAT2, 
        (double*) (aCHG1->data), 
        (double*) (aCHG2->data), 
        (double*) (aROT1->data), 
        (double*) (aROT2->data), 
        (double*) (aTR1->data), 
        (double*) (aTR2->data));
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);

    pyfort_result = Py_BuildValue("d",fortran_result);

    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);
    return NULL;
} 
/* end of wrapper for energ0 */

/* energ1 */
static char camm_energ1__doc__[] =
"energ1(mol1,mol2,chg1,chg2,dip1,dip2,rot1,rot2,tr1,tr2) -> energy\n"
"\n"
"Calculates the exponent-truncated first order energy between two\n"
"molecules mol1 and mol2, whose electric charge distribution is\n"
"approximated by CAMM multipole moments from charges (chg1, chg2)\n"
"to dipoles (dip1, dip2). The data arrays are expected to have atom\n"
"indices along the first axis, and coordinates along the second (apart\n"
"from charges, which should be provided in 1D arrays).\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern double energ1_(double* MOL1, double* MOL2, long* NAT1, long* NAT2, double* CHG1, double* CHG2, double* DIP1, double* DIP2, double* ROT1, double* ROT2, double* TR1, double* TR2);

static PyObject*
camm_energ1 (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    double fortran_result;
    PyArrayObject* pyarray_value;
    PyObject* MOL1;
    PyArrayObject* aMOL1;
    int eMOL1[2];
    PyObject* MOL2;
    PyArrayObject* aMOL2;
    int eMOL2[2];
    long NAT1;
    long NAT2;
    PyObject* CHG1;
    PyArrayObject* aCHG1;
    int eCHG1[1];
    PyObject* CHG2;
    PyArrayObject* aCHG2;
    int eCHG2[1];
    PyObject* DIP1;
    PyArrayObject* aDIP1;
    int eDIP1[2];
    PyObject* DIP2;
    PyArrayObject* aDIP2;
    int eDIP2[2];
    PyObject* ROT1;
    PyArrayObject* aROT1;
    int eROT1[2];
    PyObject* ROT2;
    PyArrayObject* aROT2;
    int eROT2[2];
    PyObject* TR1;
    PyArrayObject* aTR1;
    int eTR1[1];
    PyObject* TR2;
    PyArrayObject* aTR2;
    int eTR2[1];
    aMOL1 = (PyArrayObject*) 0;
    aMOL2 = (PyArrayObject*) 0;
    aCHG1 = (PyArrayObject*) 0;
    aCHG2 = (PyArrayObject*) 0;
    aDIP1 = (PyArrayObject*) 0;
    aDIP2 = (PyArrayObject*) 0;
    aROT1 = (PyArrayObject*) 0;
    aROT2 = (PyArrayObject*) 0;
    aTR1 = (PyArrayObject*) 0;
    aTR2 = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOOO|i", &MOL1, &MOL2, &CHG1, &CHG2, &DIP1, &DIP2, &ROT1, &ROT2, &TR1, &TR2, &keyoption)) {
        return NULL;
    }
    if (!(aMOL1 = do_array_in ("energ1", "MOL1", MOL1, PyArray_DOUBLE))) goto err;
    if (!(aMOL2 = do_array_in ("energ1", "MOL2", MOL2, PyArray_DOUBLE))) goto err;
    if (!(aCHG1 = do_array_in ("energ1", "CHG1", CHG1, PyArray_DOUBLE))) goto err;
    if (!(aCHG2 = do_array_in ("energ1", "CHG2", CHG2, PyArray_DOUBLE))) goto err;
    if (!(aDIP1 = do_array_in ("energ1", "DIP1", DIP1, PyArray_DOUBLE))) goto err;
    if (!(aDIP2 = do_array_in ("energ1", "DIP2", DIP2, PyArray_DOUBLE))) goto err;
    if (!(aROT1 = do_array_in ("energ1", "ROT1", ROT1, PyArray_DOUBLE))) goto err;
    if (!(aROT2 = do_array_in ("energ1", "ROT2", ROT2, PyArray_DOUBLE))) goto err;
    if (!(aTR1 = do_array_in ("energ1", "TR1", TR1, PyArray_DOUBLE))) goto err;
    if (!(aTR2 = do_array_in ("energ1", "TR2", TR2, PyArray_DOUBLE))) goto err;
    NAT1 = get_fortran_dim(aMOL1, 1);
    NAT2 = get_fortran_dim(aMOL2, 1);
    eMOL1[0] = NAT1;
    eMOL1[1] = 3;
    eMOL2[0] = NAT2;
    eMOL2[1] = 3;
    eCHG1[0] = NAT1;
    eCHG2[0] = NAT2;
    eDIP1[0] = NAT1;
    eDIP1[1] = 3;
    eDIP2[0] = NAT2;
    eDIP2[1] = 3;
    eROT1[0] = 3;
    eROT1[1] = 3;
    eROT2[0] = 3;
    eROT2[1] = 3;
    eTR1[0] = 3;
    eTR2[0] = 3;
    if (!do_size_check ("energ1", "MOL1", aMOL1, 2, eMOL1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL1->nd > 1)) {
        pyarray_value = aMOL1;
        aMOL1 = transpose_array ("energ1", "MOL1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL1) goto err;
    }
    pyarray_value = aMOL1;
    aMOL1 = make_contiguous ("energ1", "MOL1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL1) goto err;
    if (!do_size_check ("energ1", "MOL2", aMOL2, 2, eMOL2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL2->nd > 1)) {
        pyarray_value = aMOL2;
        aMOL2 = transpose_array ("energ1", "MOL2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL2) goto err;
    }
    pyarray_value = aMOL2;
    aMOL2 = make_contiguous ("energ1", "MOL2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL2) goto err;
    if (!do_size_check ("energ1", "CHG1", aCHG1, 1, eCHG1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG1->nd > 1)) {
        pyarray_value = aCHG1;
        aCHG1 = transpose_array ("energ1", "CHG1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG1) goto err;
    }
    pyarray_value = aCHG1;
    aCHG1 = make_contiguous ("energ1", "CHG1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG1) goto err;
    if (!do_size_check ("energ1", "CHG2", aCHG2, 1, eCHG2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG2->nd > 1)) {
        pyarray_value = aCHG2;
        aCHG2 = transpose_array ("energ1", "CHG2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG2) goto err;
    }
    pyarray_value = aCHG2;
    aCHG2 = make_contiguous ("energ1", "CHG2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG2) goto err;
    if (!do_size_check ("energ1", "DIP1", aDIP1, 2, eDIP1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP1->nd > 1)) {
        pyarray_value = aDIP1;
        aDIP1 = transpose_array ("energ1", "DIP1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP1) goto err;
    }
    pyarray_value = aDIP1;
    aDIP1 = make_contiguous ("energ1", "DIP1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP1) goto err;
    if (!do_size_check ("energ1", "DIP2", aDIP2, 2, eDIP2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP2->nd > 1)) {
        pyarray_value = aDIP2;
        aDIP2 = transpose_array ("energ1", "DIP2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP2) goto err;
    }
    pyarray_value = aDIP2;
    aDIP2 = make_contiguous ("energ1", "DIP2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP2) goto err;
    if (!do_size_check ("energ1", "ROT1", aROT1, 2, eROT1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT1->nd > 1)) {
        pyarray_value = aROT1;
        aROT1 = transpose_array ("energ1", "ROT1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT1) goto err;
    }
    pyarray_value = aROT1;
    aROT1 = make_contiguous ("energ1", "ROT1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT1) goto err;
    if (!do_size_check ("energ1", "ROT2", aROT2, 2, eROT2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT2->nd > 1)) {
        pyarray_value = aROT2;
        aROT2 = transpose_array ("energ1", "ROT2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT2) goto err;
    }
    pyarray_value = aROT2;
    aROT2 = make_contiguous ("energ1", "ROT2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT2) goto err;
    if (!do_size_check ("energ1", "TR1", aTR1, 1, eTR1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR1->nd > 1)) {
        pyarray_value = aTR1;
        aTR1 = transpose_array ("energ1", "TR1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR1) goto err;
    }
    pyarray_value = aTR1;
    aTR1 = make_contiguous ("energ1", "TR1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR1) goto err;
    if (!do_size_check ("energ1", "TR2", aTR2, 1, eTR2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR2->nd > 1)) {
        pyarray_value = aTR2;
        aTR2 = transpose_array ("energ1", "TR2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR2) goto err;
    }
    pyarray_value = aTR2;
    aTR2 = make_contiguous ("energ1", "TR2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR2) goto err;
    fortran_result = energ1_((double*) (aMOL1->data), 
        (double*) (aMOL2->data), 
        &NAT1, 
        &NAT2, 
        (double*) (aCHG1->data), 
        (double*) (aCHG2->data), 
        (double*) (aDIP1->data), 
        (double*) (aDIP2->data), 
        (double*) (aROT1->data), 
        (double*) (aROT2->data), 
        (double*) (aTR1->data), 
        (double*) (aTR2->data));
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);

    pyfort_result = Py_BuildValue("d",fortran_result);

    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);
    return NULL;
} 
/* end of wrapper for energ1 */

/* energ2 */
static char camm_energ2__doc__[] =
"energ2(mol1,mol2,chg1,chg2,dip1,dip2,qad1,qad2,rot1,rot2,tr1,tr2) -> energy\n"
"\n"
"Calculates the exponent-truncated second order energy between two\n"
"molecules mol1 and mol2, whose electric charge distribution is\n"
"approximated by CAMM multipole moments from charges (chg1, chg2)\n"
"up to quadrupoles. All the data arrays are expected to have atom indices\n"
"along the first axis, and coordinates along the second (apart from\n"
"charges, which should be provided in 1D arrays). The expected order\n"
"of quadrupole moments is XX,YY,ZZ,XY,XZ,YZ.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern double energ2_(double* MOL1, double* MOL2, long* NAT1, long* NAT2, double* CHG1, double* CHG2, double* DIP1, double* DIP2, double* QAD1, double* QAD2, double* ROT1, double* ROT2, double* TR1, double* TR2);

static PyObject*
camm_energ2 (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    double fortran_result;
    PyArrayObject* pyarray_value;
    PyObject* MOL1;
    PyArrayObject* aMOL1;
    int eMOL1[2];
    PyObject* MOL2;
    PyArrayObject* aMOL2;
    int eMOL2[2];
    long NAT1;
    long NAT2;
    PyObject* CHG1;
    PyArrayObject* aCHG1;
    int eCHG1[1];
    PyObject* CHG2;
    PyArrayObject* aCHG2;
    int eCHG2[1];
    PyObject* DIP1;
    PyArrayObject* aDIP1;
    int eDIP1[2];
    PyObject* DIP2;
    PyArrayObject* aDIP2;
    int eDIP2[2];
    PyObject* QAD1;
    PyArrayObject* aQAD1;
    int eQAD1[2];
    PyObject* QAD2;
    PyArrayObject* aQAD2;
    int eQAD2[2];
    PyObject* ROT1;
    PyArrayObject* aROT1;
    int eROT1[2];
    PyObject* ROT2;
    PyArrayObject* aROT2;
    int eROT2[2];
    PyObject* TR1;
    PyArrayObject* aTR1;
    int eTR1[1];
    PyObject* TR2;
    PyArrayObject* aTR2;
    int eTR2[1];
    aMOL1 = (PyArrayObject*) 0;
    aMOL2 = (PyArrayObject*) 0;
    aCHG1 = (PyArrayObject*) 0;
    aCHG2 = (PyArrayObject*) 0;
    aDIP1 = (PyArrayObject*) 0;
    aDIP2 = (PyArrayObject*) 0;
    aQAD1 = (PyArrayObject*) 0;
    aQAD2 = (PyArrayObject*) 0;
    aROT1 = (PyArrayObject*) 0;
    aROT2 = (PyArrayObject*) 0;
    aTR1 = (PyArrayObject*) 0;
    aTR2 = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOOOOO|i", &MOL1, &MOL2, &CHG1, &CHG2, &DIP1, &DIP2, &QAD1, &QAD2, &ROT1, &ROT2, &TR1, &TR2, &keyoption)) {
        return NULL;
    }
    if (!(aMOL1 = do_array_in ("energ2", "MOL1", MOL1, PyArray_DOUBLE))) goto err;
    if (!(aMOL2 = do_array_in ("energ2", "MOL2", MOL2, PyArray_DOUBLE))) goto err;
    if (!(aCHG1 = do_array_in ("energ2", "CHG1", CHG1, PyArray_DOUBLE))) goto err;
    if (!(aCHG2 = do_array_in ("energ2", "CHG2", CHG2, PyArray_DOUBLE))) goto err;
    if (!(aDIP1 = do_array_in ("energ2", "DIP1", DIP1, PyArray_DOUBLE))) goto err;
    if (!(aDIP2 = do_array_in ("energ2", "DIP2", DIP2, PyArray_DOUBLE))) goto err;
    if (!(aQAD1 = do_array_in ("energ2", "QAD1", QAD1, PyArray_DOUBLE))) goto err;
    if (!(aQAD2 = do_array_in ("energ2", "QAD2", QAD2, PyArray_DOUBLE))) goto err;
    if (!(aROT1 = do_array_in ("energ2", "ROT1", ROT1, PyArray_DOUBLE))) goto err;
    if (!(aROT2 = do_array_in ("energ2", "ROT2", ROT2, PyArray_DOUBLE))) goto err;
    if (!(aTR1 = do_array_in ("energ2", "TR1", TR1, PyArray_DOUBLE))) goto err;
    if (!(aTR2 = do_array_in ("energ2", "TR2", TR2, PyArray_DOUBLE))) goto err;
    NAT1 = get_fortran_dim(aMOL1, 1);
    NAT2 = get_fortran_dim(aMOL2, 1);
    eMOL1[0] = NAT1;
    eMOL1[1] = 3;
    eMOL2[0] = NAT2;
    eMOL2[1] = 3;
    eCHG1[0] = NAT1;
    eCHG2[0] = NAT2;
    eDIP1[0] = NAT1;
    eDIP1[1] = 3;
    eDIP2[0] = NAT2;
    eDIP2[1] = 3;
    eQAD1[0] = NAT1;
    eQAD1[1] = 6;
    eQAD2[0] = NAT2;
    eQAD2[1] = 6;
    eROT1[0] = 3;
    eROT1[1] = 3;
    eROT2[0] = 3;
    eROT2[1] = 3;
    eTR1[0] = 3;
    eTR2[0] = 3;
    if (!do_size_check ("energ2", "MOL1", aMOL1, 2, eMOL1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL1->nd > 1)) {
        pyarray_value = aMOL1;
        aMOL1 = transpose_array ("energ2", "MOL1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL1) goto err;
    }
    pyarray_value = aMOL1;
    aMOL1 = make_contiguous ("energ2", "MOL1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL1) goto err;
    if (!do_size_check ("energ2", "MOL2", aMOL2, 2, eMOL2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL2->nd > 1)) {
        pyarray_value = aMOL2;
        aMOL2 = transpose_array ("energ2", "MOL2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL2) goto err;
    }
    pyarray_value = aMOL2;
    aMOL2 = make_contiguous ("energ2", "MOL2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL2) goto err;
    if (!do_size_check ("energ2", "CHG1", aCHG1, 1, eCHG1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG1->nd > 1)) {
        pyarray_value = aCHG1;
        aCHG1 = transpose_array ("energ2", "CHG1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG1) goto err;
    }
    pyarray_value = aCHG1;
    aCHG1 = make_contiguous ("energ2", "CHG1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG1) goto err;
    if (!do_size_check ("energ2", "CHG2", aCHG2, 1, eCHG2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG2->nd > 1)) {
        pyarray_value = aCHG2;
        aCHG2 = transpose_array ("energ2", "CHG2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG2) goto err;
    }
    pyarray_value = aCHG2;
    aCHG2 = make_contiguous ("energ2", "CHG2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG2) goto err;
    if (!do_size_check ("energ2", "DIP1", aDIP1, 2, eDIP1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP1->nd > 1)) {
        pyarray_value = aDIP1;
        aDIP1 = transpose_array ("energ2", "DIP1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP1) goto err;
    }
    pyarray_value = aDIP1;
    aDIP1 = make_contiguous ("energ2", "DIP1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP1) goto err;
    if (!do_size_check ("energ2", "DIP2", aDIP2, 2, eDIP2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP2->nd > 1)) {
        pyarray_value = aDIP2;
        aDIP2 = transpose_array ("energ2", "DIP2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP2) goto err;
    }
    pyarray_value = aDIP2;
    aDIP2 = make_contiguous ("energ2", "DIP2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP2) goto err;
    if (!do_size_check ("energ2", "QAD1", aQAD1, 2, eQAD1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQAD1->nd > 1)) {
        pyarray_value = aQAD1;
        aQAD1 = transpose_array ("energ2", "QAD1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQAD1) goto err;
    }
    pyarray_value = aQAD1;
    aQAD1 = make_contiguous ("energ2", "QAD1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQAD1) goto err;
    if (!do_size_check ("energ2", "QAD2", aQAD2, 2, eQAD2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQAD2->nd > 1)) {
        pyarray_value = aQAD2;
        aQAD2 = transpose_array ("energ2", "QAD2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQAD2) goto err;
    }
    pyarray_value = aQAD2;
    aQAD2 = make_contiguous ("energ2", "QAD2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQAD2) goto err;
    if (!do_size_check ("energ2", "ROT1", aROT1, 2, eROT1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT1->nd > 1)) {
        pyarray_value = aROT1;
        aROT1 = transpose_array ("energ2", "ROT1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT1) goto err;
    }
    pyarray_value = aROT1;
    aROT1 = make_contiguous ("energ2", "ROT1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT1) goto err;
    if (!do_size_check ("energ2", "ROT2", aROT2, 2, eROT2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT2->nd > 1)) {
        pyarray_value = aROT2;
        aROT2 = transpose_array ("energ2", "ROT2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT2) goto err;
    }
    pyarray_value = aROT2;
    aROT2 = make_contiguous ("energ2", "ROT2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT2) goto err;
    if (!do_size_check ("energ2", "TR1", aTR1, 1, eTR1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR1->nd > 1)) {
        pyarray_value = aTR1;
        aTR1 = transpose_array ("energ2", "TR1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR1) goto err;
    }
    pyarray_value = aTR1;
    aTR1 = make_contiguous ("energ2", "TR1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR1) goto err;
    if (!do_size_check ("energ2", "TR2", aTR2, 1, eTR2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR2->nd > 1)) {
        pyarray_value = aTR2;
        aTR2 = transpose_array ("energ2", "TR2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR2) goto err;
    }
    pyarray_value = aTR2;
    aTR2 = make_contiguous ("energ2", "TR2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR2) goto err;
    fortran_result = energ2_((double*) (aMOL1->data), 
        (double*) (aMOL2->data), 
        &NAT1, 
        &NAT2, 
        (double*) (aCHG1->data), 
        (double*) (aCHG2->data), 
        (double*) (aDIP1->data), 
        (double*) (aDIP2->data), 
        (double*) (aQAD1->data), 
        (double*) (aQAD2->data), 
        (double*) (aROT1->data), 
        (double*) (aROT2->data), 
        (double*) (aTR1->data), 
        (double*) (aTR2->data));
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aQAD1);
    Py_XDECREF((PyObject*) aQAD2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);

    pyfort_result = Py_BuildValue("d",fortran_result);

    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aQAD1);
    Py_XDECREF((PyObject*) aQAD2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);
    return NULL;
} 
/* end of wrapper for energ2 */

/* energ3 */
static char camm_energ3__doc__[] =
"energ3(mol1,mol2,chg1,chg2,dip1,dip2,qad1,qad2,oct1,oct2,rot1,rot2,tr1,tr2) -> energy\n"
"\n"
"Calculates the exponent-truncated third order energy between two\n"
"molecules mol1 and mol2, whose electric charge distribution is\n"
"approximated by CAMM multipole moments from charges (chg1, chg2)\n"
"up to octupoles. All the data arrays are expected to have atom indices\n"
"along the first axis, and coordinates along the second (apart from\n"
"charges, which should be provided in 1D arrays). The expected order\n"
"of higher moments is XX,YY,ZZ,XY,XZ,YZ for quadrupoles and XXX,YYY,\n"
"ZZZ,XYY,XXY,XXZ,XZZ,YZZ,YYZ,XYZ for octupoles.\n"
"All input should be in atomic units (coordinates in Bohrs).\n"
"Assumes that the coordinates and CAMM are always the original ones\n"
"and the current spatial arrangement is defined by rot(ation) and\n"
"tr(anslation) matrices.\n";

extern double energ3_(double* MOL1, double* MOL2, long* NAT1, long* NAT2, double* CHG1, double* CHG2, double* DIP1, double* DIP2, double* QAD1, double* QAD2, double* OCT1, double* OCT2, double* ROT1, double* ROT2, double* TR1, double* TR2);

static PyObject*
camm_energ3 (PyObject* unused, PyObject* args) {

    PyObject *pyfort_result;
    int keyoption;
    double fortran_result;
    PyArrayObject* pyarray_value;
    PyObject* MOL1;
    PyArrayObject* aMOL1;
    int eMOL1[2];
    PyObject* MOL2;
    PyArrayObject* aMOL2;
    int eMOL2[2];
    long NAT1;
    long NAT2;
    PyObject* CHG1;
    PyArrayObject* aCHG1;
    int eCHG1[1];
    PyObject* CHG2;
    PyArrayObject* aCHG2;
    int eCHG2[1];
    PyObject* DIP1;
    PyArrayObject* aDIP1;
    int eDIP1[2];
    PyObject* DIP2;
    PyArrayObject* aDIP2;
    int eDIP2[2];
    PyObject* QAD1;
    PyArrayObject* aQAD1;
    int eQAD1[2];
    PyObject* QAD2;
    PyArrayObject* aQAD2;
    int eQAD2[2];
    PyObject* OCT1;
    PyArrayObject* aOCT1;
    int eOCT1[2];
    PyObject* OCT2;
    PyArrayObject* aOCT2;
    int eOCT2[2];
    PyObject* ROT1;
    PyArrayObject* aROT1;
    int eROT1[2];
    PyObject* ROT2;
    PyArrayObject* aROT2;
    int eROT2[2];
    PyObject* TR1;
    PyArrayObject* aTR1;
    int eTR1[1];
    PyObject* TR2;
    PyArrayObject* aTR2;
    int eTR2[1];
    aMOL1 = (PyArrayObject*) 0;
    aMOL2 = (PyArrayObject*) 0;
    aCHG1 = (PyArrayObject*) 0;
    aCHG2 = (PyArrayObject*) 0;
    aDIP1 = (PyArrayObject*) 0;
    aDIP2 = (PyArrayObject*) 0;
    aQAD1 = (PyArrayObject*) 0;
    aQAD2 = (PyArrayObject*) 0;
    aOCT1 = (PyArrayObject*) 0;
    aOCT2 = (PyArrayObject*) 0;
    aROT1 = (PyArrayObject*) 0;
    aROT2 = (PyArrayObject*) 0;
    aTR1 = (PyArrayObject*) 0;
    aTR2 = (PyArrayObject*) 0;
    keyoption = default_option;

    if(!PyArg_ParseTuple(args, "OOOOOOOOOOOOOO|i", &MOL1, &MOL2, &CHG1, &CHG2, &DIP1, &DIP2, &QAD1, &QAD2, &OCT1, &OCT2, &ROT1, &ROT2, &TR1, &TR2, &keyoption)) {
        return NULL;
    }
    if (!(aMOL1 = do_array_in ("energ3", "MOL1", MOL1, PyArray_DOUBLE))) goto err;
    if (!(aMOL2 = do_array_in ("energ3", "MOL2", MOL2, PyArray_DOUBLE))) goto err;
    if (!(aCHG1 = do_array_in ("energ3", "CHG1", CHG1, PyArray_DOUBLE))) goto err;
    if (!(aCHG2 = do_array_in ("energ3", "CHG2", CHG2, PyArray_DOUBLE))) goto err;
    if (!(aDIP1 = do_array_in ("energ3", "DIP1", DIP1, PyArray_DOUBLE))) goto err;
    if (!(aDIP2 = do_array_in ("energ3", "DIP2", DIP2, PyArray_DOUBLE))) goto err;
    if (!(aQAD1 = do_array_in ("energ3", "QAD1", QAD1, PyArray_DOUBLE))) goto err;
    if (!(aQAD2 = do_array_in ("energ3", "QAD2", QAD2, PyArray_DOUBLE))) goto err;
    if (!(aOCT1 = do_array_in ("energ3", "OCT1", OCT1, PyArray_DOUBLE))) goto err;
    if (!(aOCT2 = do_array_in ("energ3", "OCT2", OCT2, PyArray_DOUBLE))) goto err;
    if (!(aROT1 = do_array_in ("energ3", "ROT1", ROT1, PyArray_DOUBLE))) goto err;
    if (!(aROT2 = do_array_in ("energ3", "ROT2", ROT2, PyArray_DOUBLE))) goto err;
    if (!(aTR1 = do_array_in ("energ3", "TR1", TR1, PyArray_DOUBLE))) goto err;
    if (!(aTR2 = do_array_in ("energ3", "TR2", TR2, PyArray_DOUBLE))) goto err;
    NAT1 = get_fortran_dim(aMOL1, 1);
    NAT2 = get_fortran_dim(aMOL2, 1);
    eMOL1[0] = NAT1;
    eMOL1[1] = 3;
    eMOL2[0] = NAT2;
    eMOL2[1] = 3;
    eCHG1[0] = NAT1;
    eCHG2[0] = NAT2;
    eDIP1[0] = NAT1;
    eDIP1[1] = 3;
    eDIP2[0] = NAT2;
    eDIP2[1] = 3;
    eQAD1[0] = NAT1;
    eQAD1[1] = 6;
    eQAD2[0] = NAT2;
    eQAD2[1] = 6;
    eOCT1[0] = NAT1;
    eOCT1[1] = 10;
    eOCT2[0] = NAT2;
    eOCT2[1] = 10;
    eROT1[0] = 3;
    eROT1[1] = 3;
    eROT2[0] = 3;
    eROT2[1] = 3;
    eTR1[0] = 3;
    eTR2[0] = 3;
    if (!do_size_check ("energ3", "MOL1", aMOL1, 2, eMOL1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL1->nd > 1)) {
        pyarray_value = aMOL1;
        aMOL1 = transpose_array ("energ3", "MOL1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL1) goto err;
    }
    pyarray_value = aMOL1;
    aMOL1 = make_contiguous ("energ3", "MOL1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL1) goto err;
    if (!do_size_check ("energ3", "MOL2", aMOL2, 2, eMOL2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aMOL2->nd > 1)) {
        pyarray_value = aMOL2;
        aMOL2 = transpose_array ("energ3", "MOL2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aMOL2) goto err;
    }
    pyarray_value = aMOL2;
    aMOL2 = make_contiguous ("energ3", "MOL2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aMOL2) goto err;
    if (!do_size_check ("energ3", "CHG1", aCHG1, 1, eCHG1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG1->nd > 1)) {
        pyarray_value = aCHG1;
        aCHG1 = transpose_array ("energ3", "CHG1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG1) goto err;
    }
    pyarray_value = aCHG1;
    aCHG1 = make_contiguous ("energ3", "CHG1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG1) goto err;
    if (!do_size_check ("energ3", "CHG2", aCHG2, 1, eCHG2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aCHG2->nd > 1)) {
        pyarray_value = aCHG2;
        aCHG2 = transpose_array ("energ3", "CHG2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aCHG2) goto err;
    }
    pyarray_value = aCHG2;
    aCHG2 = make_contiguous ("energ3", "CHG2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aCHG2) goto err;
    if (!do_size_check ("energ3", "DIP1", aDIP1, 2, eDIP1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP1->nd > 1)) {
        pyarray_value = aDIP1;
        aDIP1 = transpose_array ("energ3", "DIP1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP1) goto err;
    }
    pyarray_value = aDIP1;
    aDIP1 = make_contiguous ("energ3", "DIP1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP1) goto err;
    if (!do_size_check ("energ3", "DIP2", aDIP2, 2, eDIP2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aDIP2->nd > 1)) {
        pyarray_value = aDIP2;
        aDIP2 = transpose_array ("energ3", "DIP2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aDIP2) goto err;
    }
    pyarray_value = aDIP2;
    aDIP2 = make_contiguous ("energ3", "DIP2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aDIP2) goto err;
    if (!do_size_check ("energ3", "QAD1", aQAD1, 2, eQAD1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQAD1->nd > 1)) {
        pyarray_value = aQAD1;
        aQAD1 = transpose_array ("energ3", "QAD1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQAD1) goto err;
    }
    pyarray_value = aQAD1;
    aQAD1 = make_contiguous ("energ3", "QAD1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQAD1) goto err;
    if (!do_size_check ("energ3", "QAD2", aQAD2, 2, eQAD2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aQAD2->nd > 1)) {
        pyarray_value = aQAD2;
        aQAD2 = transpose_array ("energ3", "QAD2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aQAD2) goto err;
    }
    pyarray_value = aQAD2;
    aQAD2 = make_contiguous ("energ3", "QAD2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aQAD2) goto err;
    if (!do_size_check ("energ3", "OCT1", aOCT1, 2, eOCT1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aOCT1->nd > 1)) {
        pyarray_value = aOCT1;
        aOCT1 = transpose_array ("energ3", "OCT1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aOCT1) goto err;
    }
    pyarray_value = aOCT1;
    aOCT1 = make_contiguous ("energ3", "OCT1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aOCT1) goto err;
    if (!do_size_check ("energ3", "OCT2", aOCT2, 2, eOCT2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aOCT2->nd > 1)) {
        pyarray_value = aOCT2;
        aOCT2 = transpose_array ("energ3", "OCT2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aOCT2) goto err;
    }
    pyarray_value = aOCT2;
    aOCT2 = make_contiguous ("energ3", "OCT2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aOCT2) goto err;
    if (!do_size_check ("energ3", "ROT1", aROT1, 2, eROT1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT1->nd > 1)) {
        pyarray_value = aROT1;
        aROT1 = transpose_array ("energ3", "ROT1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT1) goto err;
    }
    pyarray_value = aROT1;
    aROT1 = make_contiguous ("energ3", "ROT1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT1) goto err;
    if (!do_size_check ("energ3", "ROT2", aROT2, 2, eROT2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aROT2->nd > 1)) {
        pyarray_value = aROT2;
        aROT2 = transpose_array ("energ3", "ROT2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aROT2) goto err;
    }
    pyarray_value = aROT2;
    aROT2 = make_contiguous ("energ3", "ROT2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aROT2) goto err;
    if (!do_size_check ("energ3", "TR1", aTR1, 1, eTR1, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR1->nd > 1)) {
        pyarray_value = aTR1;
        aTR1 = transpose_array ("energ3", "TR1", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR1) goto err;
    }
    pyarray_value = aTR1;
    aTR1 = make_contiguous ("energ3", "TR1", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR1) goto err;
    if (!do_size_check ("energ3", "TR2", aTR2, 1, eTR2, keyoption & MIRROR_OPTION)) goto err;
    if ((keyoption & TRANSPOSE_OPTION) && (aTR2->nd > 1)) {
        pyarray_value = aTR2;
        aTR2 = transpose_array ("energ3", "TR2", pyarray_value);
        Py_DECREF(pyarray_value);
        if(!aTR2) goto err;
    }
    pyarray_value = aTR2;
    aTR2 = make_contiguous ("energ3", "TR2", pyarray_value);
    Py_DECREF(pyarray_value);
    if(!aTR2) goto err;
    fortran_result = energ3_((double*) (aMOL1->data), 
        (double*) (aMOL2->data), 
        &NAT1, 
        &NAT2, 
        (double*) (aCHG1->data), 
        (double*) (aCHG2->data), 
        (double*) (aDIP1->data), 
        (double*) (aDIP2->data), 
        (double*) (aQAD1->data), 
        (double*) (aQAD2->data), 
        (double*) (aOCT1->data), 
        (double*) (aOCT2->data), 
        (double*) (aROT1->data), 
        (double*) (aROT2->data), 
        (double*) (aTR1->data), 
        (double*) (aTR2->data));
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aQAD1);
    Py_XDECREF((PyObject*) aQAD2);
    Py_XDECREF((PyObject*) aOCT1);
    Py_XDECREF((PyObject*) aOCT2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);

    pyfort_result = Py_BuildValue("d",fortran_result);

    return pyfort_result;
err:
    Py_XDECREF((PyObject*) aMOL1);
    Py_XDECREF((PyObject*) aMOL2);
    Py_XDECREF((PyObject*) aCHG1);
    Py_XDECREF((PyObject*) aCHG2);
    Py_XDECREF((PyObject*) aDIP1);
    Py_XDECREF((PyObject*) aDIP2);
    Py_XDECREF((PyObject*) aQAD1);
    Py_XDECREF((PyObject*) aQAD2);
    Py_XDECREF((PyObject*) aOCT1);
    Py_XDECREF((PyObject*) aOCT2);
    Py_XDECREF((PyObject*) aROT1);
    Py_XDECREF((PyObject*) aROT2);
    Py_XDECREF((PyObject*) aTR1);
    Py_XDECREF((PyObject*) aTR2);
    return NULL;
} 
/* end of wrapper for energ3 */

static struct PyMethodDef camm_methods[] = {
   {"epchrg", (PyCFunction) camm_epchrg, METH_VARARGS, camm_epchrg__doc__},
   {"epdip", (PyCFunction) camm_epdip, METH_VARARGS, camm_epdip__doc__},
   {"epquad", (PyCFunction) camm_epquad, METH_VARARGS, camm_epquad__doc__},
   {"epoct", (PyCFunction) camm_epoct, METH_VARARGS, camm_epoct__doc__},
   {"efchrg", (PyCFunction) camm_efchrg, METH_VARARGS, camm_efchrg__doc__},
   {"efdip", (PyCFunction) camm_efdip, METH_VARARGS, camm_efdip__doc__},
   {"efquad", (PyCFunction) camm_efquad, METH_VARARGS, camm_efquad__doc__},
   {"efoct", (PyCFunction) camm_efoct, METH_VARARGS, camm_efoct__doc__},
   {"energ0", (PyCFunction) camm_energ0, METH_VARARGS, camm_energ0__doc__},
   {"energ1", (PyCFunction) camm_energ1, METH_VARARGS, camm_energ1__doc__},
   {"energ2", (PyCFunction) camm_energ2, METH_VARARGS, camm_energ2__doc__},
   {"energ3", (PyCFunction) camm_energ3, METH_VARARGS, camm_energ3__doc__},
   {"set_pyfort_option", (PyCFunction) set_pyfort_option, METH_VARARGS, 
           "set_pyfort_option (value) sets default value of option keyword."},
   {NULL,          NULL, 0, NULL}/* sentinel */
};

static char camm_module_documentation[] =
"Fortran interface module camm";

void initcamm(void)
{
        PyObject *m, *d, *j;
 
        import_array ();
        m = Py_InitModule4("camm", camm_methods,
                camm_module_documentation,
                (PyObject*)NULL,PYTHON_API_VERSION);
 
        d = PyModule_GetDict(m);
        ErrorObject = PyString_FromString("camm.error");
        PyDict_SetItemString(d, "error", ErrorObject);
        j = PyInt_FromLong((long) TRANSPOSE_OPTION);
        PyDict_SetItemString(d, "TRANSPOSE", j);
        Py_XDECREF(j);
        j = PyInt_FromLong((long) MIRROR_OPTION);
        PyDict_SetItemString(d, "MIRROR", j);
        Py_XDECREF(j);
        j = PyInt_FromLong(0L);
        PyDict_SetItemString(d, "NONE", j);
        Py_XDECREF(j);

        if (PyErr_Occurred()) {
            Py_FatalError("can't initialize module camm");
        }
}

/* C++ trailer */
#ifdef __CPLUSCPLUS__
}
#endif
