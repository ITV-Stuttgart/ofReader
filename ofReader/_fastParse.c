/*
 * Fast conversion of ASCII lists of OpenFOAM to binary values.
 *
 * The numbers are converted with the algorithm of Eisel and Lemire, see
 *   D. Lemire, "Number Parsing at a Gigabyte per Second", Software: Practice
 *   and Experience 51 (8), 2021
 * which gives the correctly rounded value, i.e., the same result as strtod.
 * The rare numbers this algorithm cannot decide are converted by Python.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <string.h>
#include <float.h>

#define MIN_EXP10 -348
#define MAX_EXP10 347
#define N_POWERS (MAX_EXP10 - MIN_EXP10 + 1)

/* 128 bit mantissas of the powers of ten (rounded down), stored as the
 * lower and the upper 64 bit. Set by setPowersOfTen(). */
static uint64_t powersOfTen[N_POWERS][2];
static int powersOfTenSet = 0;

/* Powers of ten which are exact as double */
static const double exactPowersOfTen[23] = {
    1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
    1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};

/* The product of two doubles is only rounded once if the intermediate
 * results are not kept in a higher precision */
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0
#define EXACT_DOUBLE_ARITHMETIC 1
#else
#define EXACT_DOUBLE_ARITHMETIC 0
#endif


/* Convert mantissa*10^exp10 to a double. Returns 0 if the correctly rounded
 * value cannot be decided. */
static int eiselLemire(uint64_t mantissa, int exp10, int negative, double *value)
{
#ifdef __SIZEOF_INT128__
    if (!powersOfTenSet || exp10 < MIN_EXP10 || exp10 > MAX_EXP10) {
        return 0;
    }
    const uint64_t *power = powersOfTen[exp10 - MIN_EXP10];

    /* Normalization */
    int leadingZeros = __builtin_clzll(mantissa);
    mantissa <<= leadingZeros;
    /* 217706/65536 is log2(10). The division has to round down, thus it is
     * not written as a shift of the possibly negative value. */
    int64_t exp2Of10 = (217706 * (int64_t)exp10 + ((int64_t)1 << 40)) / 65536 - ((int64_t)1 << 24);
    uint64_t exp2 = (uint64_t)(exp2Of10 + 64 + 1023) - (uint64_t)leadingZeros;

    /* Multiplication */
    unsigned __int128 product = (unsigned __int128)mantissa * power[1];
    uint64_t high = (uint64_t)(product >> 64);
    uint64_t low = (uint64_t)product;

    /* Wider approximation */
    if ((high & 0x1FF) == 0x1FF && low + mantissa < mantissa) {
        unsigned __int128 product2 = (unsigned __int128)mantissa * power[0];
        uint64_t high2 = (uint64_t)(product2 >> 64);
        uint64_t low2 = (uint64_t)product2;
        uint64_t mergedHigh = high;
        uint64_t mergedLow = low + high2;
        if (mergedLow < low) {
            mergedHigh++;
        }
        if ((mergedHigh & 0x1FF) == 0x1FF && mergedLow + 1 == 0 && low2 + mantissa < mantissa) {
            return 0;
        }
        high = mergedHigh;
        low = mergedLow;
    }

    /* Shifting to 54 bits */
    uint64_t msb = high >> 63;
    uint64_t result = high >> (msb + 9);
    exp2 -= 1 ^ msb;

    /* Half-way ambiguity */
    if (low == 0 && (high & 0x1FF) == 0 && (result & 3) == 1) {
        return 0;
    }

    /* From 54 to 53 bits */
    result += result & 1;
    result >>= 1;
    if (result >> 53 > 0) {
        result >>= 1;
        exp2 += 1;
    }
    /* Subnormal numbers and infinity are not handled */
    if (exp2 - 1 >= 0x7FF - 1) {
        return 0;
    }
    uint64_t bits = exp2 << 52 | (result & 0x000FFFFFFFFFFFFFULL);
    if (negative) {
        bits |= 0x8000000000000000ULL;
    }
    memcpy(value, &bits, sizeof(double));
    return 1;
#else
    return 0;
#endif
}


static inline int isSpace(unsigned char c)
{
    return c == ' ' || c == '\n' || c == '\t' || c == '\r' || c == '\v' || c == '\f';
}


/* Scan significant digits without testing mantissa capacity on every digit.
 * Leading zeroes do not consume the 19-digit mantissa budget. */
static inline const unsigned char *scanDigits(
    const unsigned char *q, const unsigned char *end, uint64_t *mantissa,
    int *nDigits, int *anyDigits, int *simple)
{
    const unsigned char *start = q;
    if (*mantissa == 0) {
        while (q < end && *q == '0') {
            q++;
        }
    }
    const unsigned char *significant = q;
    Py_ssize_t available = end - q;
    int room = 19 - *nDigits;
    const unsigned char *limit = q + (available < room ? available : room);
    while (limit - q >= 2) {
        unsigned a = (unsigned char)(q[0] - '0');
        unsigned b = (unsigned char)(q[1] - '0');
        if (a > 9 || b > 9) {
            break;
        }
        *mantissa = *mantissa * 100 + a*10 + b;
        q += 2;
    }
    unsigned char digit;
    while (q < limit && (digit = (unsigned char)(*q - '0')) < 10) {
        *mantissa = *mantissa * 10 + digit;
        q++;
    }
    *nDigits += (int)(q - significant);
    if (q < end && (unsigned char)(*q - '0') < 10) {
        *simple = 0;
        do {
            q++;
        } while (q < end && (unsigned char)(*q - '0') < 10);
    }
    *anyDigits |= q != start;
    return q;
}


/* Convert mantissa*10^exp10 with a mantissa unequal zero to a double. Returns
 * 0 if the correctly rounded value cannot be decided. */
static inline int toDouble(uint64_t mantissa, int exp10, int negative, double *value)
{
    if (EXACT_DOUBLE_ARITHMETIC && exp10 >= -22 && exp10 <= 22 && mantissa <= ((uint64_t)1 << 53)) {
        /* Both numbers are exact, thus the result is rounded once */
        *value = (double)mantissa;
        if (exp10 < 0) {
            *value /= exactPowersOfTen[-exp10];
        } else {
            *value *= exactPowersOfTen[exp10];
        }
        if (negative) {
            *value = -*value;
        }
        return 1;
    }
    return eiselLemire(mantissa, exp10, negative, value);
}


/* Convert the number in [token,tokenEnd) with Python. Returns 0 and sets a
 * ValueError if it is not a number. */
static int convertWithPython(const unsigned char *token, const unsigned char *tokenEnd, double *value)
{
    char local[64];
    Py_ssize_t length = tokenEnd - token;
    char *text = length < (Py_ssize_t)sizeof(local) ? local : PyMem_Malloc(length + 1);
    if (!text) {
        PyErr_NoMemory();
        return 0;
    }
    memcpy(text, token, length);
    text[length] = '\0';
    char *textEnd = NULL;
    *value = PyOS_string_to_double(text, &textEnd, NULL);
    int valid = !PyErr_Occurred() && textEnd == text + length;
    if (text != local) {
        PyMem_Free(text);
    }
    if (valid) {
        return 1;
    }
    PyErr_Clear();
    PyErr_SetString(PyExc_ValueError, "The data block contains an entry that is not a number");
    return 0;
}


/*
 * parse(buffer, out, nBrackets) -> (nValues, nParsed, nBrackets, done)
 *
 * Convert the white space separated numbers in buffer and store them in out,
 * an array of float64, float32, int64 or int32. Opening brackets are skipped.
 * nBrackets closing brackets are skipped as well, the next one is the end of
 * the list. A number at the end of the buffer may be incomplete and is not
 * converted.
 *
 * Returns the number of stored values, the number of parsed bytes of the
 * buffer, the closing brackets left to skip, and if the end of the list was
 * found.
 */
/* Specialize the shared scanner for ordinary lists and positions so ordinary
 * scalar/vector reads do not pay for coordinate selection on every token. */
#ifdef __GNUC__
__attribute__((always_inline))
#endif
static inline PyObject *parseValues(PyObject *args, int positions)
{
    Py_buffer buffer, out;
    PyObject *outObject;
    Py_ssize_t nBrackets, components = 0, component = 0;
    int parsed = positions
        ? PyArg_ParseTuple(args, "y*Onnn", &buffer, &outObject, &nBrackets, &components, &component)
        : PyArg_ParseTuple(args, "y*On", &buffer, &outObject, &nBrackets);
    if (!parsed) {
        return NULL;
    }
    if (components < 0 || (positions && components < 3) || component < 0 ||
        (components ? component >= components : component != 0)) {
        PyBuffer_Release(&buffer);
        PyErr_SetString(PyExc_ValueError, "Invalid particle component count or offset");
        return NULL;
    }
    if (PyObject_GetBuffer(outObject, &out, PyBUF_WRITABLE | PyBUF_FORMAT | PyBUF_C_CONTIGUOUS) < 0) {
        PyBuffer_Release(&buffer);
        return NULL;
    }

    const char *format = out.format ? out.format : "B";
    if (format[0] == '<' || format[0] == '=' || format[0] == '@') {
        format++;
    }
    int isFloat = (format[0] == 'd' || format[0] == 'f') && format[1] == '\0';
    int isInteger = (format[0] == 'i' || format[0] == 'l' || format[0] == 'q') && format[1] == '\0';
    if ((!isFloat && !isInteger) || (out.itemsize != 4 && out.itemsize != 8) ||
        (positions && !isFloat)) {
        PyBuffer_Release(&buffer);
        PyBuffer_Release(&out);
        PyErr_SetString(PyExc_TypeError, "out has to be an array of float64, float32, int64 or int32");
        return NULL;
    }

    const unsigned char *start = (const unsigned char *)buffer.buf;
    const unsigned char *end = start + buffer.len;
    const unsigned char *p = start;
    char *outPtr = (char *)out.buf;
    const Py_ssize_t itemsize = out.itemsize;
    const Py_ssize_t capacity = out.len / itemsize;
    Py_ssize_t nValues = 0, nStored = 0;
    int done = 0;
    int failed = 0;

    while (p < end) {
        unsigned char c = *p;
        if (isSpace(c) || c == '(') {
            p++;
            continue;
        }
        if (c == ')') {
            p++;
            if (nBrackets == 0) {
                done = 1;
                break;
            }
            nBrackets--;
            continue;
        }

        /* Start of a number */
        const unsigned char *token = p;
        const unsigned char *q = p;
        int negative = 0;
        if (*q == '-' || *q == '+') {
            negative = *q == '-';
            q++;
        }

        uint64_t mantissa = 0;
        int nDigits = 0;   /* Significant digits, at most 19 fit in 64 bit */
        int anyDigits = 0;
        int simple = 1;    /* Number is of the form the fast conversion handles */
        int exp10 = 0;
        unsigned char digit;

        q = scanDigits(q, end, &mantissa, &nDigits, &anyDigits, &simple);

        if (isFloat) {
            if (q < end && *q == '.') {
                q++;
                const unsigned char *fraction = q;
                q = scanDigits(q, end, &mantissa, &nDigits, &anyDigits, &simple);
                exp10 -= (int)(q - fraction);
            }
            if (q < end && (*q == 'e' || *q == 'E') && anyDigits) {
                q++;
                int negativeExp = 0;
                if (q < end && (*q == '-' || *q == '+')) {
                    negativeExp = *q == '-';
                    q++;
                }
                int exponent = 0;
                int anyExpDigits = 0;
                while (q < end && (digit = (unsigned char)(*q - '0')) < 10) {
                    if (exponent < 100000) {
                        exponent = exponent * 10 + digit;
                    }
                    anyExpDigits = 1;
                    q++;
                }
                if (!anyExpDigits) {
                    simple = 0;
                }
                exp10 += negativeExp ? -exponent : exponent;
            }
        }
        if (!anyDigits) {
            simple = 0;
        }

        /* The number has to be followed by a separator */
        if (q < end && !(isSpace(*q) || *q == ')' || *q == '(')) {
            simple = 0;
            while (q < end && !(isSpace(*q) || *q == ')' || *q == '(')) {
                q++;
            }
        }
        if (q == end) {
            /* The number may continue in the next chunk of the file */
            break;
        }

        /* Position records contain coordinates followed by addressing labels.
         * Validate those tokens but neither convert nor store them. */
        int store = !positions || component < 3;
        if (store && nStored == capacity) {
            PyErr_SetString(PyExc_ValueError, "The data block contains more values than expected");
            failed = 1;
            break;
        }

        if (isFloat) {
            double value;
            if (!simple) {
                if (!convertWithPython(token, q, &value)) {
                    failed = 1;
                    break;
                }
            } else if (!store) {
                value = 0.0;
            } else if (mantissa == 0) {
                value = negative ? -0.0 : 0.0;
            } else if (!toDouble(mantissa, exp10, negative, &value)) {
                if (!convertWithPython(token, q, &value)) {
                    failed = 1;
                    break;
                }
            }
            if (!store) {
                /* The numeric token was validated above. */
            } else if (itemsize == 8) {
                memcpy(outPtr, &value, 8);
            } else {
                float value32 = (float)value;
                memcpy(outPtr, &value32, 4);
            }
        } else {
            uint64_t limit = (uint64_t)INT64_MAX + (uint64_t)negative;
            if (!simple || mantissa > limit) {
                PyErr_SetString(PyExc_ValueError, "The data block contains an entry that is not an integer");
                failed = 1;
                break;
            }
            int64_t value = mantissa == (UINT64_C(1) << 63) ? INT64_MIN :
                            (negative ? -(int64_t)mantissa : (int64_t)mantissa);
            if (itemsize == 8) {
                memcpy(outPtr, &value, 8);
            } else {
                if (value < INT32_MIN || value > INT32_MAX) {
                    PyErr_SetString(PyExc_ValueError, "The data block contains an integer that does not fit in 32 bit");
                    failed = 1;
                    break;
                }
                int32_t value32 = (int32_t)value;
                memcpy(outPtr, &value32, 4);
            }
        }
        if (store) {
            outPtr += itemsize;
            nStored++;
        }
        if (positions && ++component == components) {
            component = 0;
        }
        nValues++;
        p = q;
    }

    Py_ssize_t nParsed = p - start;
    PyBuffer_Release(&buffer);
    PyBuffer_Release(&out);
    if (failed) {
        return NULL;
    }
    return Py_BuildValue("nnnO", nValues, nParsed, nBrackets, done ? Py_True : Py_False);
}


static PyObject *parse(PyObject *self, PyObject *args)
{
    return parseValues(args, 0);
}


static PyObject *parsePositions(PyObject *self, PyObject *args)
{
    return parseValues(args, 1);
}


/* setPowersOfTen(table): set the 128 bit mantissas of the powers of ten
 * 1e-348 to 1e347, given as pairs of the lower and the upper 64 bit */
static PyObject *setPowersOfTen(PyObject *self, PyObject *args)
{
    Py_buffer table;
    if (!PyArg_ParseTuple(args, "y*", &table)) {
        return NULL;
    }
    if (table.len != (Py_ssize_t)sizeof(powersOfTen)) {
        PyBuffer_Release(&table);
        PyErr_SetString(PyExc_ValueError, "The table of the powers of ten has the wrong size");
        return NULL;
    }
    memcpy(powersOfTen, table.buf, sizeof(powersOfTen));
    powersOfTenSet = 1;
    PyBuffer_Release(&table);
    Py_RETURN_NONE;
}


static PyMethodDef methods[] = {
    {"parsePositions", parsePositions, METH_VARARGS,
     "Parse position records, storing only the first three components."},
    {"parse", parse, METH_VARARGS,
     "parse(buffer, out, nBrackets) -> (nValues, nParsed, nBrackets, done)\n\n"
     "Convert the ASCII numbers of a list in buffer and store them in out."},
    {"setPowersOfTen", setPowersOfTen, METH_VARARGS,
     "Set the table of the powers of ten used to convert the numbers."},
    {NULL, NULL, 0, NULL}};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_fastParse",
    "Fast conversion of ASCII lists of OpenFOAM to binary values", -1, methods};

PyMODINIT_FUNC PyInit__fastParse(void)
{
    return PyModule_Create(&module);
}
