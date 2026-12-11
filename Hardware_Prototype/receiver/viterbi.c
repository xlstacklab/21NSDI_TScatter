/* Soft-decision Viterbi decoder for the 802.11 convolutional code (K = 7, g0 = 133, g1 = 171 octal).
 * llr: 2*n values (A0 B0 A1 B1 ...), positive = bit 0 more likely, 0 = erased (punctured).
 * out: n decoded bits. Starts in state 0, traces back from the best end state.
 * Build: gcc -O2 -shared -fPIC viterbi.c -o libviterbi.so */
#include <stdlib.h>

static int par(int x) { x ^= x >> 4; x ^= x >> 2; x ^= x >> 1; return x & 1; }

int viterbi(const float *llr, int n, unsigned char *out)
{
    static int ready = 0;
    static unsigned char oa[128], ob[128];
    if (!ready) {
        for (int r = 0; r < 128; r++) { oa[r] = par(r & 0x5B); ob[r] = par(r & 0x79); }
        ready = 1;
    }
    unsigned char *dec = (unsigned char *)malloc((size_t)n * 64);
    if (!dec) return -1;
    float pm[64], npm[64];
    for (int s = 0; s < 64; s++) pm[s] = s == 0 ? 0.0f : -1e9f;
    for (int k = 0; k < n; k++) {
        float la = llr[2 * k], lb = llr[2 * k + 1], mx = -1e30f;
        for (int ns = 0; ns < 64; ns++) {
            int in = ns >> 5, s0 = (ns & 0x1F) << 1, s1 = s0 | 1;
            int r0 = (in << 6) | s0, r1 = (in << 6) | s1;
            float m0 = pm[s0] + (oa[r0] ? -la : la) + (ob[r0] ? -lb : lb);
            float m1 = pm[s1] + (oa[r1] ? -la : la) + (ob[r1] ? -lb : lb);
            if (m1 > m0) { npm[ns] = m1; dec[(size_t)k * 64 + ns] = 1; }
            else { npm[ns] = m0; dec[(size_t)k * 64 + ns] = 0; }
            if (npm[ns] > mx) mx = npm[ns];
        }
        for (int s = 0; s < 64; s++) pm[s] = npm[s] - mx;
    }
    int st = 0; float mx = -1e30f;
    for (int s = 0; s < 64; s++) if (pm[s] > mx) { mx = pm[s]; st = s; }
    for (int k = n - 1; k >= 0; k--) {
        out[k] = (unsigned char)(st >> 5);
        st = ((st & 0x1F) << 1) | dec[(size_t)k * 64 + st];
    }
    free(dec);
    return 0;
}
