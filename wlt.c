/* WLT 身份证照片解码库 —— 由 wlt2-bmp.pascal 逐语句移植的 C 实现。
   包含：QM 自适应算术解码器、整数小波（掩码引导逆变换）、
   掩码层（描迹链码 + Gouraud 背景）以及 SPIHT 主体解码。 */

#include "wlt.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* 基础工具                                                            */
/* ------------------------------------------------------------------ */

/* 算术右移：负数向 -inf 补符号（对应 Pascal 的 ASR 辅助函数） */
static inline int asr(int x, int n)
{
    if (x < 0)
        return ~((~x) >> n);
    return x >> n;
}

/* 绝对值 */
static inline int sabs(int v)
{
    return (v + asr(v, 31)) ^ asr(v, 31);
}

/* 32 位左移，移位位数按 x86 语义取模 32（对应 Delphi 变量 shl） */
static inline int shl32(int v, int n)
{
    return (int)((uint32_t)v << (n & 31));
}

/* 整数除法：与 Delphi 一致（向零截断后再按符号修正） */
static inline int cdiv(int a, int b)
{
    int r = a / b;
    if ((a % b != 0) && ((a < 0) ^ (b < 0)))
        r++;
    return r;
}

/* 半值远离零的四舍五入 */
static inline int sa_round(double x)
{
    if (x >= 0.0)
        return (int)(x + 0.5);
    return (int)(x - 0.5);
}

/* ------------------------------------------------------------------ */
/* QM 自适应二进制算术解码器                                           */
/* ------------------------------------------------------------------ */

/* 概率状态表：[Qe, NLPS, NMPS, SW]，113 项 */
static const int QState[113][4] = {
    {0x5A1D, 0x01, 0x01, 0x01}, {0x2586, 0x0E, 0x02, 0x00}, {0x1114, 0x10, 0x03, 0x00},
    {0x080B, 0x12, 0x04, 0x00}, {0x03D8, 0x14, 0x05, 0x00}, {0x01DA, 0x17, 0x06, 0x00},
    {0x00E5, 0x19, 0x07, 0x00}, {0x006F, 0x1C, 0x08, 0x00}, {0x0036, 0x1E, 0x09, 0x00},
    {0x001A, 0x21, 0x0A, 0x00}, {0x000D, 0x23, 0x0B, 0x00}, {0x0006, 0x09, 0x0C, 0x00},
    {0x0003, 0x0A, 0x0D, 0x00}, {0x0001, 0x0C, 0x0D, 0x00}, {0x5A7F, 0x0F, 0x0F, 0x01},
    {0x3F25, 0x24, 0x10, 0x00}, {0x2CF2, 0x26, 0x11, 0x00}, {0x207C, 0x27, 0x12, 0x00},
    {0x17B9, 0x28, 0x13, 0x00}, {0x1182, 0x2A, 0x14, 0x00}, {0x0CEF, 0x2B, 0x15, 0x00},
    {0x09A1, 0x2D, 0x16, 0x00}, {0x072F, 0x2E, 0x17, 0x00}, {0x055C, 0x30, 0x18, 0x00},
    {0x0406, 0x31, 0x19, 0x00}, {0x0303, 0x33, 0x1A, 0x00}, {0x0240, 0x34, 0x1B, 0x00},
    {0x01B1, 0x36, 0x1C, 0x00}, {0x0144, 0x38, 0x1D, 0x00}, {0x00F5, 0x39, 0x1E, 0x00},
    {0x00B7, 0x3B, 0x1F, 0x00}, {0x008A, 0x3C, 0x20, 0x00}, {0x0068, 0x3E, 0x21, 0x00},
    {0x004E, 0x3F, 0x22, 0x00}, {0x003B, 0x20, 0x23, 0x00}, {0x002C, 0x21, 0x09, 0x00},
    {0x5AE1, 0x25, 0x25, 0x01}, {0x484C, 0x40, 0x26, 0x00}, {0x3A0D, 0x41, 0x27, 0x00},
    {0x2EF1, 0x43, 0x28, 0x00}, {0x261F, 0x44, 0x29, 0x00}, {0x1F33, 0x45, 0x2A, 0x00},
    {0x19A8, 0x46, 0x2B, 0x00}, {0x1518, 0x48, 0x2C, 0x00}, {0x1177, 0x49, 0x2D, 0x00},
    {0x0E74, 0x4A, 0x2E, 0x00}, {0x0BFB, 0x4B, 0x2F, 0x00}, {0x09F8, 0x4D, 0x30, 0x00},
    {0x0861, 0x4E, 0x31, 0x00}, {0x0706, 0x4F, 0x32, 0x00}, {0x05CD, 0x30, 0x33, 0x00},
    {0x04DE, 0x32, 0x34, 0x00}, {0x040F, 0x32, 0x35, 0x00}, {0x0363, 0x33, 0x36, 0x00},
    {0x02D4, 0x34, 0x37, 0x00}, {0x025C, 0x35, 0x38, 0x00}, {0x01F8, 0x36, 0x39, 0x00},
    {0x01A4, 0x37, 0x3A, 0x00}, {0x0160, 0x38, 0x3B, 0x00}, {0x0125, 0x39, 0x3C, 0x00},
    {0x00F6, 0x3A, 0x3D, 0x00}, {0x00CB, 0x3B, 0x3E, 0x00}, {0x00AB, 0x3D, 0x3F, 0x00},
    {0x008F, 0x3D, 0x20, 0x00}, {0x5B12, 0x41, 0x41, 0x01}, {0x4D04, 0x50, 0x42, 0x00},
    {0x412C, 0x51, 0x43, 0x00}, {0x37D8, 0x52, 0x44, 0x00}, {0x2FE8, 0x53, 0x45, 0x00},
    {0x293C, 0x54, 0x46, 0x00}, {0x2379, 0x56, 0x47, 0x00}, {0x1EDF, 0x57, 0x48, 0x00},
    {0x1AA9, 0x57, 0x49, 0x00}, {0x174E, 0x48, 0x4A, 0x00}, {0x1424, 0x48, 0x4B, 0x00},
    {0x119C, 0x4A, 0x4C, 0x00}, {0x0F6B, 0x4A, 0x4D, 0x00}, {0x0D51, 0x4B, 0x4E, 0x00},
    {0x0BB6, 0x4D, 0x4F, 0x00}, {0x0A40, 0x4D, 0x30, 0x00}, {0x5832, 0x50, 0x51, 0x01},
    {0x4D1C, 0x58, 0x52, 0x00}, {0x438E, 0x59, 0x53, 0x00}, {0x3BDD, 0x5A, 0x54, 0x00},
    {0x34EE, 0x5B, 0x55, 0x00}, {0x2EAE, 0x5C, 0x56, 0x00}, {0x299A, 0x5D, 0x57, 0x00},
    {0x2516, 0x56, 0x47, 0x00}, {0x5570, 0x58, 0x59, 0x01}, {0x4CA9, 0x5F, 0x5A, 0x00},
    {0x44D9, 0x60, 0x5B, 0x00}, {0x3E22, 0x61, 0x5C, 0x00}, {0x3824, 0x63, 0x5D, 0x00},
    {0x32B4, 0x63, 0x5E, 0x00}, {0x2E17, 0x5D, 0x56, 0x00}, {0x56A8, 0x5F, 0x60, 0x01},
    {0x4F46, 0x65, 0x61, 0x00}, {0x47E5, 0x66, 0x62, 0x00}, {0x41CF, 0x67, 0x63, 0x00},
    {0x3C3D, 0x68, 0x64, 0x00}, {0x375E, 0x63, 0x5D, 0x00}, {0x5231, 0x69, 0x66, 0x00},
    {0x4C0F, 0x6A, 0x67, 0x00}, {0x4639, 0x6B, 0x68, 0x00}, {0x415E, 0x67, 0x63, 0x00},
    {0x5627, 0x69, 0x6A, 0x01}, {0x50E7, 0x6C, 0x6B, 0x00}, {0x4B85, 0x6D, 0x67, 0x00},
    {0x5597, 0x6E, 0x6D, 0x00}, {0x504F, 0x6F, 0x6B, 0x00}, {0x5A10, 0x6E, 0x6F, 0x01},
    {0x5522, 0x70, 0x6D, 0x00}, {0x59EB, 0x70, 0x6F, 0x01}
};

#define WLT_QMAX 16

typedef struct {
    int bleaf0;
    int next0;
    int bleaf1;
    int next1;
} QNode;

typedef struct QModel {
    int symbols;
    int mps[WLT_QMAX];
    int index[WLT_QMAX];
    int qe[WLT_QMAX];
    QNode node[WLT_QMAX];
    int leaf;
} QModel;

typedef struct QCoder {
    const unsigned char *stream;
    int buflen;
    int FA;
    int FC;
    int FCT;
    int FB;
    int byte_counter;
    QModel bit_model;
    QModel *cur_model;
} QCoder;

static void qmodel_form_tree(QModel *m, int a, int b)
{
    if (b <= 1)
        return;
    if (a == 0)
        m->leaf = a;
    for (;;) {
        int mid = b >> 1;
        int rest = b - mid;
        if (rest > 1) {
            m->node[a].bleaf0 = 0;
            m->node[a].next0 = a + 1;
            qmodel_form_tree(m, a + 1, rest);
        } else {
            m->node[a].bleaf0 = 1;
            m->node[a].next0 = m->leaf;
            m->leaf++;
        }
        if (mid != 1) {
            m->node[a].bleaf1 = 0;
            m->node[a].next1 = a + rest;
            a = a + rest;
            b = mid;
            if (b <= 1)
                return;
            continue;
        }
        m->node[a].bleaf1 = 1;
        m->node[a].next1 = m->leaf;
        m->leaf++;
        break;
    }
}

static void qmodel_init(QModel *m, int symbols)
{
    int i;
    memset(m, 0, sizeof(*m));
    m->symbols = symbols;
    for (i = 0; i < symbols; i++) {
        m->mps[i] = 0;
        m->index[i] = 0;
        m->qe[i] = QState[0][0];
    }
    qmodel_form_tree(m, 0, symbols);
}

static inline void qmodel_estimate_mps(QModel *m, int i)
{
    int ni = QState[m->index[i]][2];
    m->index[i] = ni;
    m->qe[i] = QState[ni][0];
}

static inline void qmodel_estimate_lps(QModel *m, int i)
{
    int old = m->index[i];
    if (QState[old][3] == 1)
        m->mps[i] = 1 - m->mps[i];
    int ni = QState[old][1];
    m->index[i] = ni;
    m->qe[i] = QState[ni][0];
}

static inline int qcoder_read_file_byte(QCoder *q)
{
    int r = 0;
    if (q->byte_counter < q->buflen)
        r = q->stream[q->byte_counter];
    q->byte_counter++;
    return r;
}

static void qcoder_byte_in(QCoder *q)
{
    int b = qcoder_read_file_byte(q);
    q->FB = b & 0xFF;
    if (b == 0xFF) {
        int b2 = qcoder_read_file_byte(q);
        q->FB = b2 & 0xFF;
        if (b2 == 0)
            q->FC = (int)((uint32_t)q->FC | 0xFF00u);
    } else {
        q->FC = (int)((uint32_t)q->FC + ((uint32_t)q->FB << 8));
    }
}

static int qcoder_init(QCoder *q, const unsigned char *stream, int len)
{
    memset(q, 0, sizeof(*q));
    q->stream = stream;
    q->buflen = len;
    q->byte_counter = 1;
    if (len <= 0 || stream[0] != 0x6F)
        return -1;
    q->FA = 0x80 << 9;
    q->FC = 0;
    qcoder_byte_in(q);
    q->FC = (int)((uint32_t)q->FC << 8);
    qcoder_byte_in(q);
    q->FCT = 0;
    q->FC = (int)((uint32_t)q->FC << 8);
    qmodel_init(&q->bit_model, 2);
    return 0;
}

static void qcoder_renorm(QCoder *q)
{
    do {
        if (q->FCT == 0) {
            qcoder_byte_in(q);
            q->FCT = 8;
        }
        q->FA = q->FA << 1;
        q->FC = (int)((uint32_t)q->FC << 1);
        q->FCT--;
    } while (!(q->FA > 0x7FFF));
}

static int qcoder_cond_mps_exchange(QCoder *q, int i)
{
    QModel *m = q->cur_model;
    if (q->FA >= m->qe[i]) {
        int r = m->mps[i];
        qmodel_estimate_mps(m, i);
        return r;
    }
    int r = 1 - m->mps[i];
    qmodel_estimate_lps(m, i);
    return r;
}

static int qcoder_cond_lps_exchange(QCoder *q, int i)
{
    QModel *m = q->cur_model;
    int c16 = (int)(((uint32_t)q->FC >> 16) & 0xFFFFu);
    int d = c16 - q->FA;
    int res;
    if (q->FA < m->qe[i]) {
        res = m->mps[i];
        q->FA = m->qe[i];
        qmodel_estimate_mps(m, i);
    } else {
        res = 1 - m->mps[i];
        q->FA = m->qe[i];
        qmodel_estimate_lps(m, i);
    }
    int clow = (int)((uint32_t)q->FC & 0xFFFFu);
    q->FC = (int)(((uint32_t)d << 16) | (uint32_t)clow);
    return res;
}

static int qdecode(QCoder *q, int i)
{
    QModel *m = q->cur_model;
    int a = q->FA - m->qe[i];
    int c16 = (int)(((uint32_t)q->FC >> 16) & 0xFFFFu);
    q->FA = a;
    if (c16 >= a) {
        int r = qcoder_cond_lps_exchange(q, i);
        qcoder_renorm(q);
        return r;
    }
    if (a > 0x7FFF)
        return m->mps[i];
    int r = qcoder_cond_mps_exchange(q, i);
    qcoder_renorm(q);
    return r;
}

static int qmodel_decode_tree(QCoder *q, QModel *m)
{
    int a = 0;
    for (;;) {
        int bit = qdecode(q, a);
        int bleaf;
        if (bit == 0) {
            bleaf = m->node[a].bleaf0;
            a = m->node[a].next0;
        } else {
            bleaf = m->node[a].bleaf1;
            a = m->node[a].next1;
        }
        if (bleaf != 0)
            return a;
    }
}

static int qcoder_decode_bit(QCoder *q)
{
    q->cur_model = &q->bit_model;
    int r = qmodel_decode_tree(q, &q->bit_model);
    q->cur_model = NULL;
    return r;
}

static int qcoder_decode_bits(QCoder *q, int n)
{
    if (n <= 0)
        return -1;
    int mask = shl32(1, n - 1);
    int v = 0;
    do {
        v = (v << 1) | qcoder_decode_bit(q);
        mask = (int)((uint32_t)mask >> 1);
    } while (mask != 0);
    return v;
}

static int qcoder_decode_symbol(QCoder *q, QModel *m)
{
    q->cur_model = m;
    int r = qmodel_decode_tree(q, m);
    q->cur_model = NULL;
    return r;
}

/* ------------------------------------------------------------------ */
/* 矩阵与掩码域整数小波                                                */
/* ------------------------------------------------------------------ */

typedef struct {
    int rows;
    int cols;
    int *data;
} Mat;

static int mat_init(Mat *m, int rows, int cols)
{
    size_t n = (size_t)rows * (size_t)cols;
    m->rows = rows;
    m->cols = cols;
    m->data = (int *)calloc(n ? n : 1, sizeof(int));
    return m->data ? 0 : -1;
}

static void mat_free(Mat *m)
{
    free(m->data);
    m->data = NULL;
}

static inline int *mat_row(Mat *m, int r)
{
    return m->data + (size_t)r * m->cols;
}

static inline int mat_at(const Mat *m, int r, int c)
{
    return m->data[(size_t)r * m->cols + c];
}

static inline int *mat_atp(Mat *m, int r, int c)
{
    return &m->data[(size_t)r * m->cols + c];
}

static void mat_clear(Mat *m)
{
    size_t n = (size_t)m->rows * (size_t)m->cols;
    if (n)
        memset(m->data, 0, n * sizeof(int));
}

static void mat_fill(Mat *m, int v)
{
    size_t n = (size_t)m->rows * (size_t)m->cols;
    size_t i;
    for (i = 0; i < n; i++)
        m->data[i] = v;
}

static void mat_copy(Mat *dst, const Mat *src)
{
    size_t n = (size_t)src->rows * (size_t)src->cols;
    if (n)
        memcpy(dst->data, src->data, n * sizeof(int));
}

static void mat_mask_emerge(Mat *m)
{
    size_t n = (size_t)m->rows * (size_t)m->cols;
    size_t i;
    for (i = 0; i < n; i++)
        m->data[i] = (m->data[i] > 0) ? 1 : 0;
}

static void sadwt1d_odd_sym_int_mask(const int *a, int *b, int len, int flag)
{
    int n2 = len >> 1;
    const int *p = a;
    const int *e = a + len;
    int j = 0;
    while (p < e) {
        b[j] = p[0];
        b[n2 + j] = p[1];
        p += 2;
        j++;
    }
    int k = 0;
    while (k < len) {
        if (a[k] != 1) {
            k++;
            continue;
        }
        int start = k;
        while (k < len && a[k] == 1)
            k++;
        if (k - start == 1) {
            int q = start >> 1;
            if (flag == 1) {
                if (b[q] == 0) {
                    b[q] = 1;
                    b[q + n2] = 0x80;
                }
            } else {
                if (b[q] == 0) {
                    b[q + n2] = 0x81;
                    b[q] = 1;
                } else if (b[q] == 0x80) {
                    b[q + n2] = 0x82;
                    b[q] = 1;
                }
            }
        }
    }
}

static void decompose_one_level_int_mask(Mat *m, int level)
{
    int h2 = m->rows >> (level - 1);
    int w2 = m->cols >> (level - 1);
    int mx = h2 >= w2 ? h2 : w2;
    int *bufA = (int *)malloc((size_t)(mx ? mx : 1) * sizeof(int));
    int *bufB = (int *)malloc((size_t)(mx ? mx : 1) * sizeof(int));
    int i, j;
    if (!bufA || !bufB) {
        free(bufA);
        free(bufB);
        return;
    }
    for (i = 0; i < h2; i++) {
        int *row = mat_row(m, i);
        memcpy(bufA, row, (size_t)w2 * sizeof(int));
        sadwt1d_odd_sym_int_mask(bufA, bufB, w2, 1);
        memcpy(row, bufB, (size_t)w2 * sizeof(int));
    }
    for (i = 0; i < w2; i++) {
        for (j = 0; j < h2; j++)
            bufA[j] = mat_at(m, j, i);
        sadwt1d_odd_sym_int_mask(bufA, bufB, h2, 2);
        for (j = 0; j < h2; j++)
            *mat_atp(m, j, i) = bufB[j];
    }
    free(bufA);
    free(bufB);
}

static void idwt_mask(const Mat *p, int level, Mat *q)
{
    int i;
    mat_copy(q, p);
    for (i = 1; i <= level; i++)
        decompose_one_level_int_mask(q, i);
}

static void syn_seg(int *dst, int *aA, int *bB, int par, int flag)
{
    const double SQRT1_2_C = 0.7071;
    const double SQRT2_C = 1.4142;
    int t, m, h;

    h = flag >> 1;
    if (flag == 1) {
        dst[0] = sa_round(aA[0] * SQRT1_2_C);
        return;
    }
    m = (flag - 1) >> 1;
    for (t = 0; t < m; t++) {
        bB[t] = sa_round(bB[t] * SQRT2_C);
        aA[t] = sa_round(aA[t] * SQRT1_2_C);
    }
    if (flag > 2) {
        if ((flag & 1) == 0) {
            bB[h - 1] = sa_round(bB[h - 1] * SQRT2_C);
            aA[h - 1] = sa_round(aA[h - 1] * SQRT1_2_C);
        } else if (par == 1) {
            bB[h] = sa_round(bB[h] * SQRT2_C);
        } else {
            aA[h] = sa_round(aA[h] * SQRT1_2_C);
        }
    }
    if (par == 1) {
        if ((flag & 1) == 0)
            dst[flag - 1] = aA[h - 1] - asr(bB[h - 1] + 1, 1);
        for (t = 0; t < m; t++)
            dst[1 + 2 * t] = aA[t] - asr(bB[t] + bB[t + 1] + 2, 2);
        if (flag > 2) {
            if ((flag & 1) == 0)
                dst[flag - 2] = bB[h - 1] - asr(1 - dst[flag - 3] - dst[flag - 1], 1);
            else
                dst[flag - 1] = dst[flag - 2] + bB[h];
        }
        for (t = 1; t < m; t++)
            dst[2 * t] = bB[t] - asr(1 - dst[2 * t - 1] - dst[2 * t + 1], 1);
        dst[0] = bB[0] + dst[1];
    } else {
        if (flag > 2) {
            if ((flag & 1) == 0)
                dst[flag - 2] = aA[h - 1] - asr(bB[h - 2] + bB[h - 1] + 2, 2);
            else
                dst[flag - 1] = aA[h] - asr(bB[h - 1] + 1, 1);
        }
        for (t = 1; t < m; t++)
            dst[2 * t] = aA[t] - asr(bB[t - 1] + bB[t] + 2, 2);
        dst[0] = aA[0] - asr(bB[0] + 1, 1);
        if ((flag & 1) == 0)
            dst[flag - 1] = bB[h - 1] + dst[flag - 2];
        for (t = 0; t < m; t++)
            dst[2 * t + 1] = bB[t] - asr(1 - dst[2 * t] - dst[2 * t + 2], 1);
    }
}

static void isadwt1d_odd_sym_int(int *low, const int *high, int *pP, int *out_,
                                 int len, int flag)
{
    int n2 = len >> 1;
    int j, k;
    for (j = 0; j < n2; j++) {
        int v = high[n2 + j];
        if (flag == 2) {
            if (v == 0x81) {
                out_[2 * j] = 0;
                out_[2 * j + 1] = 1;
            } else if (v == 0x82) {
                out_[2 * j] = 0x80;
                out_[2 * j + 1] = 1;
            } else {
                out_[2 * j] = high[j];
                out_[2 * j + 1] = v;
            }
        } else {
            if (v == 0x80) {
                out_[2 * j] = 0;
                out_[2 * j + 1] = 1;
            } else {
                out_[2 * j] = high[j];
                out_[2 * j + 1] = v;
            }
        }
    }
    for (j = 0; j < len; j++)
        pP[j] = 0;
    k = 0;
    while (k < len) {
        if (out_[k] != 1) {
            k++;
            continue;
        }
        int start = k;
        while (k < len && out_[k] == 1)
            k++;
        int runlen = k - start;
        int par = start & 1;
        if (runlen == 1)
            syn_seg(pP + start, low + (start >> 1), low + (start >> 1) + n2, par, runlen);
        else
            syn_seg(pP + start, low + ((start + 1) >> 1), low + (start >> 1) + n2, par, runlen);
    }
}

static void synthesize_one_level_int(Mat *C, Mat *D, int lvl)
{
    int w2 = C->cols >> (lvl - 1);
    int h2 = C->rows >> (lvl - 1);
    int mx = h2 >= w2 ? h2 : w2;
    int *buf1 = (int *)calloc((size_t)(mx ? mx : 1), sizeof(int));
    int *buf2 = (int *)calloc((size_t)(mx ? mx : 1), sizeof(int));
    int *buf3 = (int *)calloc((size_t)(mx ? mx : 1), sizeof(int));
    int *buf4 = (int *)calloc((size_t)(mx ? mx : 1), sizeof(int));
    int i, j;
    if (!buf1 || !buf2 || !buf3 || !buf4) {
        free(buf1);
        free(buf2);
        free(buf3);
        free(buf4);
        return;
    }
    for (i = 0; i < w2; i++) {
        for (j = 0; j < h2; j++) {
            buf1[j] = mat_at(C, j, i);
            buf2[j] = mat_at(D, j, i);
        }
        isadwt1d_odd_sym_int(buf1, buf2, buf3, buf4, h2, 2);
        for (j = 0; j < h2; j++) {
            *mat_atp(C, j, i) = buf3[j];
            *mat_atp(D, j, i) = buf4[j];
        }
    }
    for (i = 0; i < h2; i++) {
        int *crow = mat_row(C, i);
        int *drow = mat_row(D, i);
        memcpy(buf1, crow, (size_t)w2 * sizeof(int));
        memcpy(buf2, drow, (size_t)w2 * sizeof(int));
        isadwt1d_odd_sym_int(buf1, buf2, buf3, buf4, w2, 1);
        memcpy(crow, buf3, (size_t)w2 * sizeof(int));
        memcpy(drow, buf4, (size_t)w2 * sizeof(int));
    }
    free(buf1);
    free(buf2);
    free(buf3);
    free(buf4);
}

static void saidwt(const Mat *A, const Mat *B, int level, Mat *C, Mat *D)
{
    int i, j, l;
    for (i = 0; i < A->rows; i++) {
        for (j = 0; j < A->cols; j++) {
            if (mat_at(B, i, j) > 0)
                *mat_atp(C, i, j) = mat_at(A, i, j);
        }
    }
    mat_copy(D, B);
    for (l = level; l >= 1; l--)
        synthesize_one_level_int(C, D, l);
}

/* ------------------------------------------------------------------ */
/* 字节图像、描迹与掩码子系统                                          */
/* ------------------------------------------------------------------ */

typedef struct {
    int width;
    int height;
    int bits;
    unsigned char *data;
} ByteImage;

static int bimg_init(ByteImage *im, int w, int h, int bits)
{
    size_t rowbytes = (size_t)((bits * w) >> 3);
    size_t sz = rowbytes * (size_t)h;
    im->width = w;
    im->height = h;
    im->bits = bits;
    im->data = (unsigned char *)malloc(sz ? sz : 1);
    if (!im->data)
        return -1;
    memset(im->data, 0xFF, sz);
    return 0;
}

static void bimg_free(ByteImage *im)
{
    free(im->data);
    im->data = NULL;
}

static void bimg_fill(ByteImage *im, unsigned char v)
{
    size_t rowbytes = (size_t)((im->bits * im->width) >> 3);
    memset(im->data, v, rowbytes * (size_t)im->height);
}

static inline unsigned char *bimg_row(ByteImage *im, int y)
{
    size_t rowbytes = (size_t)((im->bits * im->width) >> 3);
    return im->data + rowbytes * (size_t)y;
}

typedef struct {
    int x;
    int y;
    unsigned char r, g, b, a;
} WltColorPoint;

#define WLT_TRACE_LMAX 2000

typedef struct {
    int lmax;
    int stepnum;
    int x_init;
    int y_init;
    int neck_loc;
    int rect_x1, rect_y1, rect_x2, rect_y2;
    int rect_area;
    unsigned char bytes[WLT_TRACE_LMAX];
    ByteImage *temp_img;
} WltTrace;

static const int TraceDx[9] = {0, 1, 1, 0, -1, -1, -1, 0, 1};
static const int TraceDy[9] = {0, 0, 1, 1, 1, 0, -1, -1, -1};

static void trace_info(WltTrace *tr, int key)
{
    int X = tr->x_init;
    int Y = tr->y_init;
    int minX = X, maxX = X, minY = Y, maxY = Y;
    int i, j, k, r, c, cnt;
    int prevDy, curX, curY, x2, y2;
    ByteImage *img;

    for (i = 0; i < tr->stepnum; i++) {
        int b = tr->bytes[i];
        X += TraceDx[b + 1];
        Y += TraceDy[b + 1];
        if (minX > X) minX = X;
        if (maxX < X) maxX = X;
        if (minY > Y) minY = Y;
        if (maxY < Y) maxY = Y;
    }
    tr->rect_x2 = maxX;
    tr->rect_y1 = minY;
    tr->rect_x1 = minX;
    tr->rect_y2 = maxY;
    int width = maxX - minX;
    int height = maxY - minY;
    img = (ByteImage *)malloc(sizeof(ByteImage));
    if (!img)
        return;
    if (bimg_init(img, width + 1, height + 1, 8) != 0) {
        free(img);
        return;
    }
    bimg_fill(img, 0);
    tr->temp_img = img;

    prevDy = -1;
    curX = tr->x_init - minX;
    curY = tr->y_init - minY;
    for (j = 0; j < tr->stepnum; j++) {
        int b = tr->bytes[j];
        int ddx = TraceDx[b + 1];
        int ddy = TraceDy[b + 1];
        x2 = curX + ddx;
        y2 = curY + ddy;
        if (prevDy == -ddy) {
            unsigned char *row1 = bimg_row(img, curY);
            unsigned char *row2 = bimg_row(img, y2);
            for (k = 0; k <= curX; k++)
                row1[k] ^= (unsigned char)key;
            for (k = 0; k <= x2; k++)
                row2[k] ^= (unsigned char)key;
        }
        if (prevDy == ddy) {
            unsigned char *row2 = bimg_row(img, y2);
            for (k = 0; k <= x2; k++)
                row2[k] ^= (unsigned char)key;
        }
        if (ddy != 0)
            prevDy = ddy;
        curX = x2;
        curY = y2;
    }

    bimg_row(img, tr->y_init - minY)[tr->x_init - minX] = (unsigned char)(key & 0xFF);

    curX = tr->x_init - minX;
    curY = tr->y_init - minY;
    for (j = 0; j < tr->stepnum; j++) {
        int b = tr->bytes[j];
        curX += TraceDx[b + 1];
        curY += TraceDy[b + 1];
        bimg_row(img, curY)[curX] = (unsigned char)(key & 0xFF);
    }

    cnt = 0;
    for (r = 0; r <= height; r++) {
        unsigned char *row = bimg_row(img, r);
        for (c = 0; c <= width; c++)
            if (row[c] == (unsigned char)key)
                cnt++;
    }
    tr->rect_area = cnt;
}

static void trace_fill(ByteImage *img, WltTrace *tr)
{
    int minX, maxX, minY, maxY, row, col, s;
    trace_info(tr, 0xFF);
    if (!tr->temp_img)
        return;
    minX = tr->rect_x1;
    maxX = tr->rect_x2;
    minY = tr->rect_y1;
    maxY = tr->rect_y2;
    for (row = minY; row <= maxY; row++) {
        unsigned char *srow;
        unsigned char *drow;
        if (row < 0 || row >= img->height || row < minY || row > maxY)
            continue;
        if (row - minY < 0 || row - minY >= tr->temp_img->height)
            continue;
        srow = bimg_row(tr->temp_img, row - minY);
        drow = bimg_row(img, row);
        s = 0;
        for (col = minX; col <= maxX; col++) {
            if (col >= 0 && col < img->width && s < tr->temp_img->width &&
                srow[s] == 0xFF)
                drow[col] = 0xFF;
            s++;
        }
    }
    bimg_free(tr->temp_img);
    free(tr->temp_img);
    tr->temp_img = NULL;
}

typedef struct {
    WltTrace **items;
    int count;
    WltTrace temp;
} TraceBuffer;

static void tb_init(TraceBuffer *tb)
{
    memset(tb, 0, sizeof(*tb));
}

static void tb_add_trace(TraceBuffer *tb)
{
    WltTrace *tr = (WltTrace *)calloc(1, sizeof(WltTrace));
    WltTrace **ni;
    if (!tr)
        return;
    tr->lmax = tb->temp.lmax;
    tr->stepnum = tb->temp.stepnum;
    tr->x_init = tb->temp.x_init;
    tr->y_init = tb->temp.y_init;
    tr->neck_loc = tb->temp.neck_loc;
    tr->rect_x1 = tb->temp.rect_x1;
    tr->rect_y1 = tb->temp.rect_y1;
    tr->rect_x2 = tb->temp.rect_x2;
    tr->rect_y2 = tb->temp.rect_y2;
    tr->rect_area = tb->temp.rect_area;
    memcpy(tr->bytes, tb->temp.bytes, WLT_TRACE_LMAX);
    tr->temp_img = NULL;
    ni = (WltTrace **)realloc(tb->items, (size_t)(tb->count + 1) * sizeof(WltTrace *));
    if (!ni) {
        free(tr);
        return;
    }
    tb->items = ni;
    tb->items[tb->count++] = tr;
}

static void tb_free(TraceBuffer *tb)
{
    int i;
    for (i = 0; i < tb->count; i++) {
        if (tb->items[i]) {
            if (tb->items[i]->temp_img) {
                bimg_free(tb->items[i]->temp_img);
                free(tb->items[i]->temp_img);
            }
            free(tb->items[i]);
        }
    }
    free(tb->items);
    tb->items = NULL;
    tb->count = 0;
}

typedef struct {
    int width;
    int height;
    ByteImage edge;
    TraceBuffer tb;
    int face_model;
    int mask_area_ratio;
    int clr_r, clr_g, clr_b;
    WltColorPoint points[4];
} WorkField;

static int wf_init(WorkField *wf, int width, int height)
{
    memset(wf, 0, sizeof(*wf));
    wf->width = width;
    wf->height = height;
    tb_init(&wf->tb);
    memset(&wf->edge, 0, sizeof(wf->edge));
    if (bimg_init(&wf->edge, width, height, 8) != 0)
        return -1;
    return 0;
}

static void wf_free(WorkField *wf)
{
    bimg_free(&wf->edge);
    tb_free(&wf->tb);
}

static int wf_decode(WorkField *wf, QCoder *dec, int *ref)
{
    static const int WfC8[8] = {4, 3, 5, 2, 6, 1, 7, 0};
    QModel m1;
    int deltas[8];
    int i, t, k, n, sym, v;

    qmodel_init(&m1, 8);
    for (i = 0; i < 8; i++)
        deltas[i] = WfC8[i];

    *ref = qcoder_decode_bits(dec, 1);
    if (*ref == 0) {
        wf->clr_r = (unsigned char)qcoder_decode_bits(dec, 8);
        wf->clr_g = (unsigned char)qcoder_decode_bits(dec, 8);
        wf->clr_b = (unsigned char)qcoder_decode_bits(dec, 8);
    } else {
        for (i = 0; i < 4; i++) {
            wf->points[i].x = qcoder_decode_bits(dec, 9);
            wf->points[i].y = qcoder_decode_bits(dec, 9);
            wf->points[i].r = (unsigned char)qcoder_decode_bits(dec, 8);
            wf->points[i].g = (unsigned char)qcoder_decode_bits(dec, 8);
            wf->points[i].b = (unsigned char)qcoder_decode_bits(dec, 8);
        }
    }

    n = qcoder_decode_bits(dec, 8);
    for (t = 0; t < n; t++) {
        WltTrace *tr = &wf->tb.temp;
        memset(tr, 0, sizeof(*tr));
        tr->lmax = WLT_TRACE_LMAX;
        tr->stepnum = qcoder_decode_bits(dec, 16);
        tr->x_init = qcoder_decode_bits(dec, 12);
        tr->y_init = qcoder_decode_bits(dec, 12);
        if (tr->stepnum > WLT_TRACE_LMAX)
            return -1;
        tr->bytes[0] = (unsigned char)qcoder_decode_symbol(dec, &m1);
        for (k = 1; k < tr->stepnum; k++) {
            sym = qcoder_decode_symbol(dec, &m1);
            v = deltas[sym] + ((int)tr->bytes[k - 1] - 4);
            if (v < 0)
                v += 8;
            else if (v > 7)
                v -= 8;
            tr->bytes[k] = (unsigned char)v;
        }
        tb_add_trace(&wf->tb);
    }

    if (n > 0) {
        v = qcoder_decode_bits(dec, 1);
        wf->tb.items[0]->neck_loc = v;
        if (v > 0) {
            wf->face_model = 2;
            wf->tb.items[0]->neck_loc = qcoder_decode_bits(dec, 15);
        } else {
            wf->face_model = 1;
        }
    } else {
        wf->face_model = 0;
    }
    return 0;
}

static void wf_output(WorkField *wf, ByteImage *out)
{
    int i, j, p, v, c1, c2, total;
    bimg_fill(&wf->edge, 0);
    for (i = 0; i < wf->tb.count; i++)
        trace_fill(&wf->edge, wf->tb.items[i]);

    for (i = 0; i < wf->height; i++) {
        unsigned char *mrow = bimg_row(&wf->edge, i);
        unsigned char *orow = bimg_row(out, i);
        for (p = 0; p < wf->width; p++) {
            v = mrow[p];
            if (v != 0) {
                mrow[p] = 1;
                orow[p] = 1;
            } else {
                orow[p] = 0;
            }
        }
    }

    if (wf->tb.count > 0) {
        WltTrace *tr = wf->tb.items[0];
        if (tr->neck_loc != 0 && wf->face_model == 2) {
            int lim = tr->neck_loc < wf->height ? tr->neck_loc : wf->height;
            for (i = 0; i < lim; i++) {
                unsigned char *mrow = bimg_row(&wf->edge, i);
                unsigned char *orow = bimg_row(out, i);
                for (j = 0; j < wf->width; j++)
                    if (mrow[j] == 1)
                        orow[j] = 2;
            }
        }
    }

    c1 = 0;
    c2 = 0;
    for (i = 0; i < wf->height; i++) {
        unsigned char *orow = bimg_row(out, i);
        for (j = 0; j < wf->width; j++) {
            v = orow[j];
            if (v == 1)
                c1++;
            else if (v == 2)
                c2++;
        }
    }
    total = c1 + c2;
    if (total != 0)
        wf->mask_area_ratio = (int)((float)c1 * 100.0f / (float)total);
    else
        wf->mask_area_ratio = 100;

    if (wf->face_model == 0) {
        for (i = 0; i < wf->height; i++)
            memset(bimg_row(out, i), 1, (size_t)wf->width);
    }
}

/* ------------------------------------------------------------------ */
/* Gouraud 扫描线背景插值                                              */
/* ------------------------------------------------------------------ */

typedef struct EdgeNode {
    struct EdgeNode *next;
    float x_intersect;
    float dx_per_scan;
    float r_color;
    float dr_per_scan;
    float g_color;
    float dg_per_scan;
    float b_color;
    float db_per_scan;
    int y_upper;
} EdgeNode;

static unsigned char clamp255(float v)
{
    if (v < 0.0f)
        return 0;
    if (v < 255.0f)
        return (unsigned char)(int)v;
    return 255;
}

static void insert_edge(EdgeNode *list, EdgeNode *edge)
{
    EdgeNode *p = list->next;
    while (p != NULL && !(edge->x_intersect < p->x_intersect)) {
        list = p;
        p = p->next;
    }
    edge->next = list->next;
    list->next = edge;
}

static int y_next(int y, int n, const WltColorPoint *pts)
{
    int k, yy;
    if (y >= n - 1)
        k = 0;
    else
        k = y + 1;
    yy = pts[y].y;
    while (pts[k].y == yy) {
        if (k < n - 1)
            k++;
        else
            k = 0;
    }
    return k;
}

static void make_edge_rec(const WltColorPoint *p1, const WltColorPoint *p2,
                          int shift, EdgeNode *e, EdgeNode **edges)
{
    float fdy = (float)(p2->y - p1->y);
    e->dx_per_scan = (float)(p2->x - p1->x) / fdy;
    e->x_intersect = (float)p1->x;
    e->dr_per_scan = (float)((int)p2->r - (int)p1->r) / fdy;
    e->r_color = (float)p1->r;
    e->dg_per_scan = (float)((int)p2->g - (int)p1->g) / fdy;
    e->g_color = (float)p1->g;
    e->db_per_scan = (float)((int)p2->b - (int)p1->b) / fdy;
    e->b_color = (float)p1->b;
    if (p2->y >= shift)
        e->y_upper = p2->y;
    else
        e->y_upper = p2->y - 1;
    insert_edge(edges[p1->y], e);
}

static void build_active_list(int scan, EdgeNode *active, EdgeNode **edges)
{
    EdgeNode *e = edges[scan]->next;
    while (e != NULL) {
        EdgeNode *nx = e->next;
        insert_edge(active, e);
        e = nx;
    }
}

static void fill_scan(ByteImage *img, int w, int row, EdgeNode *edges)
{
    EdgeNode *e1 = edges->next;
    if (e1 == NULL)
        return;
    for (;;) {
        EdgeNode *e2 = e1->next;
        float dR, dG, dB, cR, cG, cB;
        int x, xEnd, idx;
        unsigned char *p;
        if (e2 == NULL)
            return;
        if (e2->x_intersect == e1->x_intersect) {
            dR = dG = dB = 0.0f;
        } else {
            float t = e2->x_intersect - e1->x_intersect;
            dR = (e2->r_color - e1->r_color) / t;
            dG = (e2->g_color - e1->g_color) / t;
            dB = (e2->b_color - e1->b_color) / t;
        }
        cR = e1->r_color;
        cG = e1->g_color;
        cB = e1->b_color;
        x = (int)e1->x_intersect;
        xEnd = (int)e2->x_intersect;
        idx = x * 3;
        p = bimg_row(img, row);
        while (x < xEnd) {
            if (x >= 0 && x < w) {
                p[idx] = (unsigned char)(int)cR;
                p[idx + 1] = (unsigned char)(int)cG;
                p[idx + 2] = (unsigned char)(int)cB;
            }
            cR += dR;
            cG += dG;
            cB += dB;
            idx += 3;
            x++;
        }
        if (e1 == edges->next) {
            float fR = e1->r_color;
            float fG = e1->g_color;
            float fB = e1->b_color;
            x = (int)e1->x_intersect;
            idx = x * 3 + 2;
            while (x >= 0) {
                if (x < w) {
                    p = bimg_row(img, row);
                    p[idx - 2] = clamp255(fR);
                    p[idx - 1] = clamp255(fG);
                    p[idx] = clamp255(fB);
                }
                fR -= dR;
                fG -= dG;
                fB -= dB;
                x--;
                idx -= 3;
            }
        }
        if (e2->next == NULL) {
            float fR = e2->r_color;
            float fG = e2->g_color;
            float fB = e2->b_color;
            x = (int)e2->x_intersect;
            idx = x * 3 + 2;
            while (x < w) {
                if (x >= 0) {
                    p = bimg_row(img, row);
                    p[idx - 2] = clamp255(fR);
                    p[idx - 1] = clamp255(fG);
                    p[idx] = clamp255(fB);
                }
                fR += dR;
                fG += dG;
                fB += dB;
                x++;
                idx += 3;
            }
        }
        e1 = e2;
    }
}

static void resort_active_list(EdgeNode *active)
{
    EdgeNode *e = active->next;
    active->next = NULL;
    while (e != NULL) {
        EdgeNode *nx = e->next;
        insert_edge(active, e);
        e = nx;
    }
}

static void build_edge_list(int n, const WltColorPoint *pts, EdgeNode **edges)
{
    WltColorPoint cur, v2;
    int shift, i, cursor;
    if (n < 2)
        return;
    cur = pts[n - 1];
    shift = pts[n - 2].y;
    cursor = 0;
    for (i = 0; i < n; i++) {
        v2 = pts[cursor];
        cursor++;
        if (cur.y != v2.y) {
            EdgeNode *e = (EdgeNode *)calloc(1, sizeof(EdgeNode));
            if (!e)
                return;
            if (cur.y < v2.y)
                make_edge_rec(&cur, &v2, y_next(i, n, pts), e, edges);
            else
                make_edge_rec(&v2, &cur, shift, e, edges);
        }
        shift = cur.y;
        cur = v2;
    }
}

static void update_active_list(int scan, EdgeNode *active)
{
    EdgeNode *e = active->next;
    EdgeNode *prev = active;
    while (e != NULL) {
        EdgeNode *nx = e->next;
        if (scan >= e->y_upper) {
            prev->next = e->next;
            free(e);
        } else {
            e->x_intersect += e->dx_per_scan;
            e->r_color += e->dr_per_scan;
            e->g_color += e->dg_per_scan;
            e->b_color += e->db_per_scan;
            prev = e;
        }
        e = nx;
    }
}

static void gouraud_interpolation(ByteImage *img, int w, int h,
                                  const WltColorPoint *pts, int cnt)
{
    EdgeNode **edges;
    EdgeNode *active;
    int i, y, yFirst, yLast, x, row, i3;
    EdgeNode *e;

    if (h <= 0)
        return;
    edges = (EdgeNode **)calloc((size_t)h, sizeof(EdgeNode *));
    if (!edges)
        return;
    for (i = 0; i < h; i++) {
        edges[i] = (EdgeNode *)calloc(1, sizeof(EdgeNode));
        if (!edges[i]) {
            for (y = 0; y < i; y++)
                free(edges[y]);
            free(edges);
            return;
        }
    }
    build_edge_list(cnt, pts, edges);
    active = (EdgeNode *)calloc(1, sizeof(EdgeNode));
    if (!active) {
        for (i = 0; i < h; i++)
            free(edges[i]);
        free(edges);
        return;
    }
    yFirst = h;
    yLast = 0;
    for (y = 0; y < h; y++) {
        build_active_list(y, active, edges);
        if (active->next != NULL) {
            fill_scan(img, w, y, active);
            update_active_list(y, active);
            resort_active_list(active);
            if (yFirst > y)
                yFirst = y;
            if (yLast < y)
                yLast = y;
        }
    }

    if (yFirst < h) {
        int srowidx = (yFirst + 1 < h) ? yFirst + 1 : h - 1;
        unsigned char *srow = bimg_row(img, srowidx);
        for (x = 0; x < w; x++) {
            i3 = x * 3;
            for (row = 0; row <= yFirst; row++) {
                unsigned char *d = bimg_row(img, row);
                d[i3] = srow[i3];
                d[i3 + 1] = srow[i3 + 1];
                d[i3 + 2] = srow[i3 + 2];
            }
        }
    }
    if (yLast > 0) {
        unsigned char *srow = bimg_row(img, yLast - 1);
        for (x = 0; x < w; x++) {
            i3 = x * 3;
            for (row = yLast; row < h; row++) {
                unsigned char *d = bimg_row(img, row);
                d[i3] = srow[i3];
                d[i3 + 1] = srow[i3 + 1];
                d[i3 + 2] = srow[i3 + 2];
            }
        }
    }

    e = active->next;
    while (e != NULL) {
        EdgeNode *nx = e->next;
        free(e);
        e = nx;
    }
    for (i = 0; i < h; i++)
        free(edges[i]);
    free(edges);
    free(active);
}

/* ------------------------------------------------------------------ */
/* WLT 顶层解码器                                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    int16_t row;
    int16_t col;
} WltPosition;

typedef struct {
    WltPosition *head;
    WltPosition *buf;
    int count;
    int link_len;
    int buf_len;
    int T;
} WltLink;

static int link_init(WltLink *l, int link_len, int start_plane)
{
    l->count = 0;
    l->link_len = link_len;
    l->buf_len = 0x10000;
    l->T = start_plane + 1;
    l->head = (WltPosition *)malloc(sizeof(WltPosition) * (size_t)(link_len ? link_len : 1));
    l->buf = (WltPosition *)malloc(sizeof(WltPosition) * (size_t)l->buf_len);
    if (!l->head || !l->buf) {
        free(l->head);
        free(l->buf);
        l->head = NULL;
        l->buf = NULL;
        return -1;
    }
    return 0;
}

static void link_free(WltLink *l)
{
    free(l->head);
    free(l->buf);
    l->head = NULL;
    l->buf = NULL;
}

static int link_add_to_tail(WltLink *l, int x, int y)
{
    if (l->count >= l->link_len)
        return 0;
    l->head[l->count].row = (int16_t)x;
    l->head[l->count].col = (int16_t)y;
    l->count++;
    return 1;
}

typedef struct {
    int max_length;
    int control_length;
    int ended;
} StreamControl;

typedef struct {
    Mat A;
    Mat B;
    Mat C;
    Mat S;
    QModel models[6];
} ColorPlanes;

static int color_planes_init(ColorPlanes *cp, int rows, int cols)
{
    memset(cp, 0, sizeof(*cp));
    if (mat_init(&cp->A, rows, cols) != 0)
        return -1;
    if (mat_init(&cp->B, rows, cols) != 0)
        return -1;
    if (mat_init(&cp->C, rows, cols) != 0)
        return -1;
    if (mat_init(&cp->S, rows, cols) != 0)
        return -1;
    return 0;
}

static void color_planes_free(ColorPlanes *cp)
{
    mat_free(&cp->A);
    mat_free(&cp->B);
    mat_free(&cp->C);
    mat_free(&cp->S);
}

typedef struct Decoder {
    unsigned char input[1020];
    int mem_index;
    int err;

    int width;
    int height;
    int sample_width;
    int sample_height;
    int color_number;
    int face_model;
    int level;
    int gray;

    ColorPlanes *colors;
    Mat smask;
    Mat fmask;
    int back;
    int clr_r, clr_g, clr_b;
    WltColorPoint points[4];

    unsigned char *buf_stream;
    int buf_stream_len;

    int mask_layer;
    int FT;
    WltLink *link;
    StreamControl *control;
    QCoder *decoder;
    ColorPlanes *active;

    unsigned char *raw;
    size_t raw_len;
} Decoder;

static inline void derr(Decoder *d)
{
    d->err = 1;
}

static int read_byte(Decoder *d)
{
    if (d->mem_index + 1 > 1020) {
        derr(d);
        return 0;
    }
    return d->input[d->mem_index++];
}

static int read_int32(Decoder *d)
{
    int v;
    if (d->mem_index + 4 > 1020) {
        derr(d);
        return 0;
    }
    v = (int)((uint32_t)d->input[d->mem_index] |
              ((uint32_t)d->input[d->mem_index + 1] << 8) |
              ((uint32_t)d->input[d->mem_index + 2] << 16) |
              ((uint32_t)d->input[d->mem_index + 3] << 24));
    d->mem_index += 4;
    return v;
}

static int read_into_buf(Decoder *d, int offset, int count)
{
    if (count < 0 || offset < 0 || d->mem_index + count > 1020 ||
        offset + count > d->buf_stream_len) {
        derr(d);
        return -1;
    }
    if (count > 0)
        memcpy(d->buf_stream + offset, d->input + d->mem_index, (size_t)count);
    d->mem_index += count;
    return 0;
}

static int end_stream(Decoder *d)
{
    if (!d->control->ended && d->control->control_length &&
        d->decoder->byte_counter > d->control->max_length)
        d->control->ended = 1;
    return d->control->ended;
}

static int proc_init(Decoder *d)
{
    int b1, b2, flags, lvl;
    size_t bs;
    int k;

    read_byte(d);
    read_byte(d);
    b1 = read_byte(d);
    b2 = read_byte(d);
    d->width = b1 | (b2 << 8);
    b1 = read_byte(d);
    b2 = read_byte(d);
    d->height = b1 | (b2 << 8);
    flags = read_byte(d);
    if (d->err)
        return -1;

    d->color_number = flags >> 6;
    if (d->color_number != 1 && d->color_number != 3) {
        derr(d);
        return -1;
    }
    d->gray = (d->color_number == 1);
    d->face_model = (flags >> 4) & 3;
    d->level = flags & 0xF;
    lvl = d->level;
    if (d->width <= 0 || d->height <= 0) {
        derr(d);
        return -1;
    }
    d->sample_width = ((d->width - 1 + (1 << lvl)) >> lvl) << lvl;
    d->sample_height = ((d->height - 1 + (1 << lvl)) >> lvl) << lvl;

    bs = (size_t)d->width * (size_t)d->height * 3;
    if (bs > 0x7FFFFFFFu) {
        derr(d);
        return -1;
    }
    d->buf_stream_len = (int)bs;
    d->buf_stream = (unsigned char *)malloc(bs ? bs : 1);
    if (!d->buf_stream) {
        derr(d);
        return -1;
    }

    d->colors = (ColorPlanes *)calloc((size_t)d->color_number, sizeof(ColorPlanes));
    if (!d->colors) {
        derr(d);
        return -1;
    }
    for (k = 0; k < d->color_number; k++) {
        if (color_planes_init(&d->colors[k], d->sample_height, d->sample_width) != 0) {
            derr(d);
            return -1;
        }
    }
    if (mat_init(&d->smask, d->sample_height, d->sample_width) != 0 ||
        mat_init(&d->fmask, d->sample_height, d->sample_width) != 0) {
        derr(d);
        return -1;
    }
    return 0;
}

static int dmask(Decoder *d)
{
    ByteImage buf;
    int len, ref, i, row, col;

    if (bimg_init(&buf, d->width, d->height, 8) != 0) {
        derr(d);
        return -1;
    }
    bimg_fill(&buf, 0);

    if (d->face_model > 0) {
        len = read_int32(d);
        if (d->err) {
            bimg_free(&buf);
            return -1;
        }
        if (read_into_buf(d, 0, len) != 0) {
            bimg_free(&buf);
            return -1;
        }
        QCoder dec;
        if (qcoder_init(&dec, d->buf_stream, len) != 0) {
            derr(d);
            bimg_free(&buf);
            return -1;
        }
        WorkField wf;
        if (wf_init(&wf, d->width, d->height) != 0) {
            derr(d);
            bimg_free(&buf);
            return -1;
        }
        ref = 0;
        if (wf_decode(&wf, &dec, &ref) != 0) {
            derr(d);
            wf_free(&wf);
            bimg_free(&buf);
            return -1;
        }
        wf_output(&wf, &buf);
        d->back = ref;
        d->face_model = wf.face_model;
        if (ref == 0) {
            d->clr_r = wf.clr_r;
            d->clr_g = wf.clr_g;
            d->clr_b = wf.clr_b;
        } else {
            for (i = 0; i < 4; i++)
                d->points[i] = wf.points[i];
        }
        wf_free(&wf);
    }
    if (d->face_model == 0) {
        bimg_fill(&buf, 1);
        d->back = d->face_model;
    }
    for (row = 0; row < d->sample_height; row++) {
        for (col = 0; col < d->sample_width; col++) {
            int val = 0;
            if (row < d->height && col < d->width)
                val = bimg_row(&buf, row)[col];
            *mat_atp(&d->smask, row, col) = val;
        }
    }
    bimg_free(&buf);
    return 0;
}

static void form_fmask(Decoder *d)
{
    idwt_mask(&d->smask, d->level, &d->fmask);
}

static void init_models(Decoder *d)
{
    static const int sym_counts[6] = {3, 4, 3, 2, 2, 2};
    int k, m;
    for (k = 0; k < d->color_number; k++)
        for (m = 0; m < 6; m++)
            qmodel_init(&d->colors[k].models[m], sym_counts[m]);
}

static void term_models(Decoder *d)
{
    (void)d;
}

static int descend_from_ztr(Decoder *d, int x, int y, int level)
{
    while (level < d->level) {
        x >>= 1;
        y >>= 1;
        int v = mat_at(&d->active->B, x, y);
        if (v != 0xFF)
            return (v == 2) || (v == 4);
        level++;
    }
    return 0;
}

static int have_valid_descend(Decoder *d, int x, int y, int level)
{
    int i = 1, j = 1, xx, yy;
    while (level > 1) {
        x <<= 1;
        y <<= 1;
        i <<= 1;
        j <<= 1;
        for (xx = x; xx < x + i; xx++)
            for (yy = y; yy < y + j; yy++)
                if (mat_at(&d->fmask, xx, yy) == d->mask_layer)
                    return 1;
        level--;
    }
    return 0;
}

static void dc_scan(Decoder *d)
{
    int level, w, h, i, j, thr, bit;
    if (end_stream(d))
        return;
    level = d->level;
    w = d->sample_width >> level;
    h = d->sample_height >> level;
    thr = shl32(1, d->FT);
    for (i = 0; i < h; i++) {
        for (j = 0; j < w; j++) {
            if (mat_at(&d->fmask, i, j) != d->mask_layer)
                continue;
            if (mat_at(&d->active->C, i, j) != 0)
                continue;
            bit = qcoder_decode_symbol(d->decoder, &d->active->models[0]);
            if (end_stream(d))
                return;
            if (bit == 0) {
                *mat_atp(&d->active->A, i, j) = thr;
                *mat_atp(&d->active->B, i, j) = bit;
                *mat_atp(&d->active->C, i, j) = 1;
                link_add_to_tail(d->link, i, j);
            } else if (bit == 1) {
                *mat_atp(&d->active->A, i, j) = -thr;
                *mat_atp(&d->active->B, i, j) = bit;
                *mat_atp(&d->active->C, i, j) = 1;
                link_add_to_tail(d->link, i, j);
            } else if (bit == 2) {
                *mat_atp(&d->active->A, i, j) = 0;
                *mat_atp(&d->active->B, i, j) = bit;
            }
        }
    }
}

static int ac_scan_one(Decoder *d, int level, int thr, int r, int c)
{
    int bit;
    if (mat_at(&d->fmask, r, c) == d->mask_layer) {
        if (descend_from_ztr(d, r, c, level))
            return 0;
        if (mat_at(&d->active->C, r, c) != 0)
            return 0;
        if (level == 1)
            bit = qcoder_decode_symbol(d->decoder, &d->active->models[2]);
        else
            bit = qcoder_decode_symbol(d->decoder, &d->active->models[1]);
        if (end_stream(d))
            return 1;
        *mat_atp(&d->active->B, r, c) = bit;
        if (bit == 0) {
            *mat_atp(&d->active->A, r, c) = thr;
            *mat_atp(&d->active->C, r, c) = 1;
        } else if (bit == 1) {
            *mat_atp(&d->active->A, r, c) = -thr;
            *mat_atp(&d->active->C, r, c) = 1;
        }
        if (bit == 0 || bit == 1)
            link_add_to_tail(d->link, r, c);
    } else {
        if (level == 1)
            return 0;
        if (descend_from_ztr(d, r, c, level))
            return 0;
        if (!have_valid_descend(d, r, c, level))
            return 0;
        bit = qcoder_decode_symbol(d->decoder, &d->active->models[5]);
        if (bit == 1)
            *mat_atp(&d->active->B, r, c) = 5;
        else if (bit == 0)
            *mat_atp(&d->active->B, r, c) = 4;
    }
    return 0;
}

static void ac_scan(Decoder *d, int level, int sub)
{
    static const int ACScanTbl[8] = {0, 0, 1, 1, 0, 1, 0, 1};
    int thr, h2, w2, rowBase, rowEnd, colBase, colEnd;
    int ii, jj, stop;
    if (end_stream(d))
        return;
    thr = shl32(1, d->FT);
    h2 = d->sample_height >> level;
    w2 = d->sample_width >> level;
    rowBase = h2 * ACScanTbl[sub];
    rowEnd = rowBase + h2;
    colBase = w2 * ACScanTbl[sub + 4];
    colEnd = colBase + w2;
    stop = 0;
    if (sub == 1) {
        jj = colBase;
        while (jj < colEnd && !stop) {
            ii = rowBase;
            while (ii < rowEnd && !stop) {
                stop = ac_scan_one(d, level, thr, ii, jj);
                ii++;
            }
            jj++;
        }
    } else {
        ii = rowBase;
        while (ii < rowEnd && !stop) {
            jj = colBase;
            while (jj < colEnd && !stop) {
                stop = ac_scan_one(d, level, thr, ii, jj);
                jj++;
            }
            ii++;
        }
    }
}

static void ddomain_pass(Decoder *d)
{
    int lv;
    if (end_stream(d))
        return;
    dc_scan(d);
    for (lv = d->level; lv >= 1; lv--) {
        ac_scan(d, lv, 1);
        ac_scan(d, lv, 2);
        ac_scan(d, lv, 3);
    }
}

static void dsubordinate_pass(Decoder *d)
{
    int threshold, i, px, py, v, mag;
    if (end_stream(d))
        return;
    if (d->FT <= 0)
        return;
    threshold = shl32(1, d->FT - 1);
    for (i = 0; i < d->link->count; i++) {
        px = d->link->head[i].row;
        py = d->link->head[i].col;
        if (mat_at(&d->active->C, px, py) != 1)
            continue;
        if (mat_at(&d->fmask, px, py) != d->mask_layer)
            continue;
        v = mat_at(&d->active->A, px, py);
        mag = sabs(v);
        if (qcoder_decode_symbol(d->decoder, &d->active->models[3]) != 0)
            mag = mag | threshold;
        if (end_stream(d))
            return;
        if (v < 0)
            *mat_atp(&d->active->A, px, py) = -mag;
        else
            *mat_atp(&d->active->A, px, py) = mag;
    }
}

static inline int sabs_at(Decoder *d, int idx)
{
    int px = d->link->head[idx].row;
    int py = d->link->head[idx].col;
    return sabs(mat_at(&d->active->A, px, py));
}

static void sort_buf(Decoder *d)
{
    WltLink *l = d->link;
    int runmask, bit;
    int pos, key, p, runEnd, cntRun, src, outIdx, k1, k2, i, j, dstPos;

    runmask = shl32(1, l->T) - shl32(1, d->FT);
    bit = shl32(1, d->FT - 1);
    pos = 0;
    while (pos < l->count) {
        key = sabs_at(d, pos) & runmask;
        p = pos;
        while (p < l->count && (sabs_at(d, p) & runmask) == key)
            p++;
        runEnd = p;
        cntRun = runEnd - pos;
        src = pos;
        while (cntRun > 0) {
            outIdx = src;
            k1 = 0;
            k2 = 0;
            i = 0;
            while (k2 < l->buf_len && i < cntRun) {
                if ((sabs_at(d, src) & bit) != 0) {
                    l->head[outIdx] = l->head[src];
                    outIdx++;
                    k1++;
                } else {
                    l->buf[k2] = l->head[src];
                    k2++;
                }
                i++;
                src++;
            }
            dstPos = src - k2;
            for (j = 0; j < k2; j++)
                l->head[dstPos + j] = l->buf[j];
            cntRun = cntRun - k1 - k2;
        }
        pos = runEnd;
    }
}

static void exchange_blocks(Decoder *d, int a, int b, int c)
{
    WltLink *l = d->link;
    int gap = b - a;
    int blocklen = c - b;
    while (blocklen > 0) {
        int n = blocklen <= l->buf_len ? blocklen : l->buf_len;
        int i;
        for (i = 0; i < n; i++)
            l->buf[i] = l->head[b + i];
        for (i = gap - 1; i >= 0; i--)
            l->head[a + n + i] = l->head[a + i];
        for (i = 0; i < n; i++)
            l->head[a + i] = l->buf[i];
        a += n;
        b += n;
        blocklen -= n;
    }
}

static void resort_buf(Decoder *d)
{
    WltLink *l = d->link;
    int runmask, bit;
    int pos, key, p, runEnd, lo, mid, hi;

    runmask = shl32(1, l->T) - shl32(1, d->FT);
    bit = shl32(1, d->FT - 1);
    pos = 0;
    while (pos < l->count) {
        key = sabs_at(d, pos) & runmask;
        p = pos;
        while (p < l->count && (sabs_at(d, p) & runmask) == key)
            p++;
        runEnd = p;
        if (pos < runEnd) {
            lo = pos;
            for (;;) {
                while (lo < runEnd && (sabs_at(d, lo) & bit) == bit)
                    lo++;
                if (lo >= runEnd)
                    break;
                mid = lo;
                while (mid < runEnd && (sabs_at(d, mid) & bit) != bit)
                    mid++;
                hi = mid;
                while (hi < runEnd && (sabs_at(d, hi) & bit) == bit)
                    hi++;
                exchange_blocks(d, lo, mid, hi);
                if (hi == mid)
                    break;
                lo = lo + (hi - mid);
            }
        }
        pos = runEnd;
    }
}

static void sort_link(Decoder *d)
{
    if (d->FT > 0) {
        sort_buf(d);
        resort_buf(d);
    }
}

static int obj_decompress(Decoder *d, int layer, int *ref_out)
{
    int lens[3];
    int n, n4, i, sb;

    d->mask_layer = layer;
    init_models(d);

    n = read_int32(d);
    if (d->err)
        return -1;
    n4 = n - 4;
    lens[0] = cdiv(n4 * 85, 100) + 10;
    lens[1] = cdiv(n4 * 8, 100) + 10;
    lens[2] = (n + 26) - lens[1] - lens[0];

    for (i = 0; i < d->color_number; i++) {
        ColorPlanes *cp = &d->colors[i];
        WltLink link;
        StreamControl ctl;
        QCoder qc;

        d->active = cp;
        mat_clear(&cp->C);
        sb = read_byte(d);
        if (d->err)
            return -1;
        lens[i]--;
        d->FT = sb;
        if (link_init(&link, d->sample_width * d->sample_height, sb) != 0) {
            derr(d);
            return -1;
        }
        d->link = &link;
        if (read_into_buf(d, 0, lens[i]) != 0) {
            link_free(&link);
            d->link = NULL;
            return -1;
        }
        memset(&ctl, 0, sizeof(ctl));
        ctl.max_length = lens[i];
        if (lens[i] > 0)
            ctl.control_length = 1;
        d->control = &ctl;
        if (qcoder_init(&qc, d->buf_stream, lens[i]) != 0) {
            derr(d);
            link_free(&link);
            d->link = NULL;
            d->control = NULL;
            return -1;
        }
        d->decoder = &qc;

        while (d->FT >= 0) {
            mat_fill(&cp->B, 0xFF);
            ddomain_pass(d);
            dsubordinate_pass(d);
            sort_link(d);
            d->FT--;
            if (end_stream(d))
                break;
        }
        d->decoder = NULL;
        d->control = NULL;
        d->link = NULL;
        link_free(&link);
        if (d->err)
            return -1;
    }
    *ref_out = lens[0] + lens[1] + lens[2];
    term_models(d);
    return 0;
}

static void d_wavelet(Decoder *d, ColorPlanes *cp)
{
    Mat m1, m2, m3, m4;
    int row, col, v;

    memset(&m1, 0, sizeof(m1));
    memset(&m2, 0, sizeof(m2));
    memset(&m3, 0, sizeof(m3));
    memset(&m4, 0, sizeof(m4));
    if (mat_init(&m1, d->sample_height, d->sample_width) != 0 ||
        mat_init(&m2, d->sample_height, d->sample_width) != 0 ||
        mat_init(&m3, d->sample_height, d->sample_width) != 0 ||
        mat_init(&m4, d->sample_height, d->sample_width) != 0) {
        mat_free(&m1);
        mat_free(&m2);
        mat_free(&m3);
        mat_free(&m4);
        derr(d);
        return;
    }
    mat_copy(&m1, &cp->A);
    mat_copy(&m2, &d->smask);
    mat_mask_emerge(&m2);
    idwt_mask(&m2, d->level, &m4);
    saidwt(&m1, &m4, d->level, &m3, &m2);
    for (row = 0; row < d->height; row++) {
        for (col = 0; col < d->width; col++) {
            v = mat_at(&m3, row, col);
            if (v > 255)
                v = 255;
            else if (v < 0)
                v = 0;
            *mat_atp(&cp->A, row, col) = v;
        }
    }
    mat_free(&m1);
    mat_free(&m2);
    mat_free(&m3);
    mat_free(&m4);
}

static void ad_to_sd(Decoder *d, ColorPlanes *cp)
{
    int row, col;
    for (row = 0; row < d->sample_height; row++) {
        for (col = 0; col < d->sample_width; col++) {
            if (mat_at(&d->smask, row, col) > 0)
                *mat_atp(&cp->S, row, col) = (int)(unsigned char)mat_at(&cp->A, row, col);
        }
    }
}

static int decompress(Decoder *d)
{
    int k, layer, layers;
    int total[3];

    if (dmask(d) != 0)
        return -1;
    form_fmask(d);
    for (k = 0; k < d->color_number; k++)
        mat_clear(&d->colors[k].C);
    layers = (d->face_model == 2) ? 2 : 1;
    for (layer = 1; layer <= layers; layer++) {
        if (obj_decompress(d, layer, &total[layer]) != 0)
            return -1;
    }
    for (k = 0; k < d->color_number; k++) {
        d_wavelet(d, &d->colors[k]);
        if (d->err)
            return -1;
        ad_to_sd(d, &d->colors[k]);
    }
    return 0;
}

static void yuv2rgb(int y, int u, int v, int *R, int *G, int *B)
{
    double dy = (double)y;
    double dv = (double)(v - 128);
    double du = (double)(u - 128);
    double t;
    *R = (int)(dy + dv * 1.402);
    t = dy + du * (-0.34414);
    *G = (int)(t + dv * (-0.71414));
    *B = (int)(dy + du * 1.772);
    if (*R < 0)
        *R = 0;
    else if (*R > 255)
        *R = 255;
    if (*G < 0)
        *G = 0;
    else if (*G > 255)
        *G = 255;
    if (*B < 0)
        *B = 0;
    else if (*B > 255)
        *B = 255;
}

static void emerge_color_row(Decoder *d, unsigned char *dst, int w, int row)
{
    int col, R, G, B;
    int *yP = mat_row(&d->colors[0].S, row);
    int *uP = mat_row(&d->colors[1].S, row);
    int *vP = mat_row(&d->colors[2].S, row);
    for (col = 0; col < w; col++) {
        yuv2rgb(yP[col], uP[col], vP[col], &R, &G, &B);
        dst[0] = (unsigned char)R;
        dst[1] = (unsigned char)G;
        dst[2] = (unsigned char)B;
        dst += 3;
    }
}

static int write_color_raw(Decoder *d, int transparent)
{
    int w = d->width;
    int h = d->height;
    size_t need = (size_t)w * (size_t)h * (transparent ? 4u : 3u);
    unsigned char *out;
    unsigned char *pdst;
    int row, col;

    if (transparent) {
        out = (unsigned char *)malloc(need ? need : 1);
        if (!out) {
            derr(d);
            return -1;
        }
        pdst = out;
        for (row = 0; row < h; row++) {
            int *sRow = mat_row(&d->smask, row);
            int *yP = mat_row(&d->colors[0].S, row);
            int *uP = mat_row(&d->colors[1].S, row);
            int *vP = mat_row(&d->colors[2].S, row);
            for (col = 0; col < w; col++) {
                if (sRow[col] != 0) {
                    int tR, tG, tB;
                    yuv2rgb(yP[col], uP[col], vP[col], &tR, &tG, &tB);
                    pdst[0] = (unsigned char)tB;
                    pdst[1] = (unsigned char)tG;
                    pdst[2] = (unsigned char)tR;
                    pdst[3] = 0xFF;
                } else {
                    pdst[0] = 0;
                    pdst[1] = 0;
                    pdst[2] = 0;
                    pdst[3] = 0;
                }
                pdst += 4;
            }
        }
        d->raw = out;
        d->raw_len = need;
        return 0;
    }

    out = (unsigned char *)malloc(need ? need : 1);
    if (!out) {
        derr(d);
        return -1;
    }
    ByteImage bufRGB, buf2;
    if (bimg_init(&bufRGB, w, h, 24) != 0) {
        free(out);
        derr(d);
        return -1;
    }
    if (bimg_init(&buf2, w, h, 24) != 0) {
        bimg_free(&bufRGB);
        free(out);
        derr(d);
        return -1;
    }
    bimg_fill(&bufRGB, 0);
    bimg_fill(&buf2, 0);

    if (d->back != 0) {
        WltColorPoint vtx[4];
        int count = 0, i;
        for (i = 0; i < 4; i++) {
            if (d->points[i].x == 0 && i != 3 && d->points[i].y == 0)
                continue;
            vtx[count] = d->points[i];
            count++;
        }
        gouraud_interpolation(&buf2, w, h, vtx, count);
    }

    for (row = 0; row < h; row++) {
        unsigned char *rgbrow = bimg_row(&bufRGB, row);
        emerge_color_row(d, rgbrow, w, row);
        for (col = 0; col < w; col++) {
            if (mat_at(&d->smask, row, col) == 0) {
                if (d->back != 0) {
                    unsigned char *p2 = bimg_row(&buf2, row);
                    rgbrow[col * 3] = p2[col * 3];
                    rgbrow[col * 3 + 1] = p2[col * 3 + 1];
                    rgbrow[col * 3 + 2] = p2[col * 3 + 2];
                } else {
                    rgbrow[col * 3] = (unsigned char)d->clr_r;
                    rgbrow[col * 3 + 1] = (unsigned char)d->clr_g;
                    rgbrow[col * 3 + 2] = (unsigned char)d->clr_b;
                }
            }
        }
    }

    for (row = 1; row < h - 1; row++) {
        for (col = 1; col < w - 1; col++) {
            int flag = 0, r, c, sumR, sumG, sumB;
            unsigned char *dstrow;
            if (mat_at(&d->smask, row, col) != 0)
                continue;
            for (r = row - 1; r <= row + 1; r++)
                for (c = col - 1; c <= col + 1; c++)
                    if (mat_at(&d->smask, r, c) > 0)
                        flag = 1;
            if (flag != 1)
                continue;
            sumR = 0;
            sumG = 0;
            sumB = 0;
            for (r = row - 1; r <= row + 1; r++) {
                unsigned char *rr = bimg_row(&bufRGB, r);
                for (c = 0; c < 3; c++) {
                    sumR += rr[(col - 1 + c) * 3];
                    sumG += rr[(col - 1 + c) * 3 + 1];
                    sumB += rr[(col - 1 + c) * 3 + 2];
                }
            }
            dstrow = bimg_row(&bufRGB, row);
            dstrow[col * 3] = (unsigned char)(sumR / 9);
            dstrow[col * 3 + 1] = (unsigned char)(sumG / 9);
            dstrow[col * 3 + 2] = (unsigned char)(sumB / 9);
        }
    }

    memcpy(out, bufRGB.data, need);
    bimg_free(&bufRGB);
    bimg_free(&buf2);
    d->raw = out;
    d->raw_len = need;
    return 0;
}

static int write_gray_raw(Decoder *d)
{
    size_t need = (size_t)d->width * (size_t)d->height;
    unsigned char *out = (unsigned char *)malloc(need ? need : 1);
    int row, col;
    if (!out) {
        derr(d);
        return -1;
    }
    for (row = 0; row < d->height; row++) {
        int *arow = mat_row(&d->colors[0].A, row);
        unsigned char *dst = out + (size_t)row * (size_t)d->width;
        for (col = 0; col < d->width; col++)
            dst[col] = (unsigned char)arow[col];
    }
    d->raw = out;
    d->raw_len = need;
    return 0;
}

static int decode_core(Decoder *d, int transparent)
{
    if (proc_init(d) != 0)
        return -1;
    if (decompress(d) != 0)
        return -1;
    if (d->color_number == 3)
        return write_color_raw(d, transparent);
    return write_gray_raw(d);
}

static void decoder_cleanup(Decoder *d)
{
    int k;
    if (d->colors) {
        for (k = 0; k < d->color_number; k++)
            color_planes_free(&d->colors[k]);
        free(d->colors);
        d->colors = NULL;
    }
    mat_free(&d->smask);
    mat_free(&d->fmask);
    free(d->buf_stream);
    d->buf_stream = NULL;
    free(d->raw);
    d->raw = NULL;
}

/* ------------------------------------------------------------------ */
/* 公共 API                                                            */
/* ------------------------------------------------------------------ */

int wlt_decode(const unsigned char *data, size_t len, int transparent, WltImage *out)
{
    Decoder dec;
    int i;
    size_t npix;

    if (!out)
        return -1;
    memset(out, 0, sizeof(*out));
    if (!data || len < 1024)
        return -1;
    memset(&dec, 0, sizeof(dec));
    for (i = 0; i < 6; i++)
        dec.input[i] = data[i];
    for (i = 6; i < 1020; i++)
        dec.input[i] = (unsigned char)(data[i + 4] ^ 0x51);
    dec.mem_index = 0;
    dec.err = 0;

    if (decode_core(&dec, transparent && !dec.gray) != 0 || dec.err) {
        decoder_cleanup(&dec);
        return -1;
    }

    out->width = dec.width;
    out->height = dec.height;
    npix = (size_t)dec.width * (size_t)dec.height;
    if (dec.gray) {
        out->channels = 1;
        out->pixels = (unsigned char *)malloc(npix ? npix : 1);
        if (!out->pixels) {
            decoder_cleanup(&dec);
            return -1;
        }
        memcpy(out->pixels, dec.raw, npix);
    } else if (transparent) {
        out->channels = 4;
        out->pixels = (unsigned char *)malloc(npix ? npix * 4 : 1);
        if (!out->pixels) {
            decoder_cleanup(&dec);
            return -1;
        }
        for (i = 0; i < (int)npix; i++) {
            const unsigned char *s = dec.raw + (size_t)i * 4;
            unsigned char *dst = out->pixels + (size_t)i * 4;
            dst[0] = s[2];
            dst[1] = s[1];
            dst[2] = s[0];
            dst[3] = s[3];
        }
    } else {
        out->channels = 3;
        out->pixels = (unsigned char *)malloc(npix ? npix * 3 : 1);
        if (!out->pixels) {
            decoder_cleanup(&dec);
            return -1;
        }
        memcpy(out->pixels, dec.raw, npix * 3);
    }
    decoder_cleanup(&dec);
    return 0;
}

void wlt_image_free(WltImage *img)
{
    if (!img)
        return;
    free(img->pixels);
    img->pixels = NULL;
    img->width = 0;
    img->height = 0;
    img->channels = 0;
}

static void mem_put16(unsigned char *p, unsigned int v)
{
    p[0] = (unsigned char)(v & 0xFF);
    p[1] = (unsigned char)((v >> 8) & 0xFF);
}

static void mem_put32(unsigned char *p, uint32_t v)
{
    p[0] = (unsigned char)(v & 0xFF);
    p[1] = (unsigned char)((v >> 8) & 0xFF);
    p[2] = (unsigned char)((v >> 16) & 0xFF);
    p[3] = (unsigned char)((v >> 24) & 0xFF);
}

static int wlt_image_to_bmp(const WltImage *img, unsigned char **out_bmp, size_t *out_len)
{
    int w, h, ch, bpp, y, x;
    size_t stride, imgsize, total;
    unsigned char *buf, *dst;

    if (!img || !img->pixels || img->width <= 0 || img->height <= 0 ||
        !out_bmp || !out_len)
        return -1;
    w = img->width;
    h = img->height;
    ch = img->channels;
    if (ch != 1 && ch != 3 && ch != 4)
        return -1;
    bpp = (ch == 4) ? 32 : 24;
    stride = ((size_t)w * (size_t)bpp / 8 + 3) & ~(size_t)3;
    if ((uint64_t)stride * (uint64_t)h > 0xFFFFFFFFu - 54u)
        return -1;
    imgsize = stride * (size_t)h;
    total = 54 + imgsize;

    buf = (unsigned char *)calloc(total, 1);
    if (!buf)
        return -1;
    buf[0] = 'B';
    buf[1] = 'M';
    mem_put32(buf + 2, (uint32_t)total);
    mem_put16(buf + 6, 0);
    mem_put16(buf + 8, 0);
    mem_put32(buf + 10, 54);
    mem_put32(buf + 14, 40);
    mem_put32(buf + 18, (uint32_t)w);
    mem_put32(buf + 22, (uint32_t)h);
    mem_put16(buf + 26, 1);
    mem_put16(buf + 28, (unsigned int)bpp);
    mem_put32(buf + 30, 0);
    mem_put32(buf + 34, (uint32_t)imgsize);
    mem_put32(buf + 38, 2835);
    mem_put32(buf + 42, 2835);
    mem_put32(buf + 46, 0);
    mem_put32(buf + 50, 0);

    dst = buf + 54;
    for (y = h - 1; y >= 0; y--) {
        const unsigned char *row = img->pixels + (size_t)y * (size_t)w * (size_t)ch;
        if (ch == 1) {
            for (x = 0; x < w; x++) {
                unsigned char v = row[x];
                dst[x * 3] = v;
                dst[x * 3 + 1] = v;
                dst[x * 3 + 2] = v;
            }
        } else if (ch == 3) {
            for (x = 0; x < w; x++) {
                dst[x * 3] = row[x * 3 + 2];
                dst[x * 3 + 1] = row[x * 3 + 1];
                dst[x * 3 + 2] = row[x * 3];
            }
        } else {
            for (x = 0; x < w; x++) {
                dst[x * 4] = row[x * 4 + 2];
                dst[x * 4 + 1] = row[x * 4 + 1];
                dst[x * 4 + 2] = row[x * 4];
                dst[x * 4 + 3] = row[x * 4 + 3];
            }
        }
        dst += stride;
    }
    *out_bmp = buf;
    *out_len = total;
    return 0;
}

int wlt_to_bmp(const unsigned char *data, size_t len, int transparent,
               unsigned char **out_bmp, size_t *out_len)
{
    WltImage img;
    int rc;
    if (!out_bmp || !out_len)
        return -1;
    *out_bmp = NULL;
    *out_len = 0;
    if (wlt_decode(data, len, transparent, &img) != 0)
        return -1;
    rc = wlt_image_to_bmp(&img, out_bmp, out_len);
    wlt_image_free(&img);
    return rc;
}

int wlt_save_bmp(const char *path, const WltImage *img)
{
    FILE *f;
    unsigned char *bmp = NULL;
    size_t len = 0;
    size_t written;

    if (!path)
        return -1;
    if (wlt_image_to_bmp(img, &bmp, &len) != 0)
        return -1;
    f = fopen(path, "wb");
    if (!f) {
        free(bmp);
        return -1;
    }
    written = fwrite(bmp, 1, len, f);
    free(bmp);
    if (written != len || fclose(f) != 0)
        return -1;
    return 0;
}
