
#include <stdlib.h>
#include "gwnum.h"
#include "cpuid.h"
#include "arith_gwnum.h"
#ifdef GMP
#include <gmp.h>
#endif

#include "reliable.cpp"

gwnum convert_factor = NULL;

namespace arithmetic
{
    bool gwnumInit()
    {
        Arithmetic::arithmetics().emplace_back(new ArithmeticGW());
        return true;
    }
    bool gwnumInited = gwnumInit();

    GiantsArithmetic* GWGiantsArithmetic::alloc_gwgiants(void* gwdata, int capacity)
    {
#ifdef GMP
        if (dynamic_cast<GMPArithmetic*>(&GiantsArithmetic::default_arithmetic()) != nullptr)
            return new GWGMPArithmetic(gwdata, capacity);
#endif
        return new GWGiantsArithmetic(gwdata, capacity);
    }

    void GWGiantsArithmetic::alloc(Giant& a)
    {
        a._capacity = capacity();
        a._size = 0;
        a._data = popg(&((gwhandle*)_gwdata)->gdata, capacity())->n;
    }

    void GWGiantsArithmetic::free(Giant& a)
    {
        pushg(&((gwhandle*)_gwdata)->gdata, 1);
        a._capacity = 0;
        a._size = 0;
        a._data = nullptr;
    }

    void GWGiantsArithmetic::alloc(Giant& a, int capacity)
    {
        if (!a.empty())
            return;
        alloc(a);
    }

#define giant(x) ((::giant)&(x)._capacity)

    void GWGiantsArithmetic::inv(Giant& a, Giant& n, Giant& res)
    {
        alloc(res, abs(n._size));
        copy(a, res);
        if (res == 0)
            throw NoInverseException(res);
        invgi(&((gwhandle*)_gwdata)->gdata, 0, giant(n), giant(res));
        if (res._size < 0)
            throw NoInverseException(res);
    }

#ifdef GMP
    void GWGMPArithmetic::alloc(Giant& a)
    {
        a._capacity = (capacity()*32 + GMP_NUMB_BITS - 1)/GMP_NUMB_BITS;
        a._size = 0;
        a._data = popg(&((gwhandle*)_gwdata)->gdata, a._capacity*(GMP_NUMB_BITS/32))->n;
    }

    void GWGMPArithmetic::free(Giant& a)
    {
        pushg(&((gwhandle*)_gwdata)->gdata, 1);
        a._capacity = 0;
        a._size = 0;
        a._data = nullptr;
    }

    void GWGMPArithmetic::alloc(Giant& a, int capacity)
    {
        if (!a.empty())
            return;
        alloc(a);
    }
#endif

    ModelState* ArithmeticGW::create_state()
    {
        return new GWState(this);
    }

    ModelArithmetic* GWState::create_arithmetic()
    {
        return new GWArithmetic(this);
    }

    ModelArithmetic* GWState::create_careful_arithmetic()
    {
        return new CarefulGWArithmetic(this);
    }

    ModelArithmetic* GWState::create_reliable_arithmetic()
    {
        return new ReliableGWArithmetic(this);
    }

    void GWState::init()
    {
        if (_N)
            throw ArithmeticException(); // call done() first
        gwset_num_threads(gwdata(), arithmetic()->thread_count);
        gwset_larger_fftlen_count(gwdata(), (char)arithmetic()->next_transform);
        gwset_safety_margin(gwdata(), arithmetic()->safety_margin);
        gwset_maxmulbyconst(gwdata(), arithmetic()->max_const_mulby);
        if (arithmetic()->will_error_check)
            gwset_will_error_check(gwdata());
        if (arithmetic()->large_pages)
            gwset_use_large_pages(gwdata());
        if (arithmetic()->force_mod_type == ModType::Montgomery || arithmetic()->force_mod_type == ModType::Barrett)
            gwdata()->force_general_mod = (char)arithmetic()->force_mod_type;
        else
            gwdata()->force_general_mod = 0;
        if (arithmetic()->polymult_safety_margin > 0)
        {
            gwset_using_polymult(gwdata());
            gwset_polymult_safety_margin(gwdata(), (float)arithmetic()->polymult_safety_margin);
        }
        gwset_use_spin_wait(gwdata(), arithmetic()->spin_threads);
        if (arithmetic()->instructions == "SSE2")
        {
            gwdata()->cpu_flags &= ~(CPU_AVX | CPU_FMA3 | CPU_AVX512F);
            gwdata()->cpu_flags |= CPU_SSE2;
        }
        else if (arithmetic()->instructions == "AVX")
        {
            gwdata()->cpu_flags &= ~(CPU_FMA3 | CPU_AVX512F);
            gwdata()->cpu_flags |= CPU_AVX;
        }
        else if (arithmetic()->instructions == "FMA3")
        {
            gwdata()->cpu_flags &= ~(CPU_AVX512F);
            gwdata()->cpu_flags |= CPU_AVX | CPU_FMA3;
        }
        else if (arithmetic()->instructions == "AVX512F")
        {
            gwdata()->cpu_flags |= CPU_AVX512F;
        }
        if (arithmetic()->information_only)
            gwset_information_only(gwdata());
        _const_addin = 0;
        _const_mulby = 1;
        _const_postaddin = 0;
    }

    void GWState::setup(uint64_t k, uint64_t b, uint64_t n, int64_t c)
    {
        if (k >= (1ULL << 51) || b >= (1ULL << 32) || n >= (1ULL << 32) || std::abs(c) >= (1ULL << 30))
            throw ArithmeticException();
        Giant g;
        g.arithmetic().init((uint32_t*)&k, 2, g);
        g = g*power((Giant() = (uint32_t)b), (uint32_t)n) + c;

        init();
        if (gwsetup(gwdata(), (double)k, (uint32_t)b, (uint32_t)n, (int32_t)c))
            throw ArithmeticException();
        if (!_factor.empty() && _factor > 1)
        {
            if (g%_factor != 0)
            {
                done();
                throw ArithmeticException();
            }
            g /= _factor;
            if (gwdata()->GENERAL_MOD || gwdata()->GENERAL_MMGW_MOD)
            {
                done();
                setup(g);
                return;
            }
        }

        bit_length = (int)gwdata()->bit_length;
        if (gwdata()->GENERAL_MOD)
            bit_length /= 2;
        giants.reset(GWGiantsArithmetic::alloc_gwgiants(gwdata(), (bit_length >> 5) + 10));
        if (gwdata()->GENERAL_MOD)
            bit_length = g.bitlen();

        _N.reset(new Giant(std::move(g)));
        _fingerprint = N()%3417905339UL;
        char buf[200];
        gwfft_description(gwdata(), buf);
        _description = buf;
        _transform_length = (int)gwfftlen(gwdata());
    }

    void GWState::setup(const Giant& g)
    {
        DBGASSERT(_factor.empty() || _factor == 1);

        init();
        if (gwsetup_general_mod(gwdata(), g.data(), g.size()))
            throw ArithmeticException();

        bit_length = (int)gwdata()->bit_length;
        if (gwdata()->GENERAL_MOD)
            bit_length /= 2;
        giants.reset(GWGiantsArithmetic::alloc_gwgiants(gwdata(), (bit_length >> 5) + 10));
        if (gwdata()->GENERAL_MOD)
            bit_length = g.bitlen();

        _N.reset(new Giant(g));
        _fingerprint = *_N%3417905339UL;
        char buf[200];
        gwfft_description(gwdata(), buf);
        _description = buf;
        _transform_length = (int)gwfftlen(gwdata());
    }

    void GWState::setup(int bitlen)
    {
        init();
        if (gwsetup_without_mod(gwdata(), bitlen))
            throw ArithmeticException();
        bit_length = (int)gwdata()->bit_length;
        giants.reset(GWGiantsArithmetic::alloc_gwgiants(gwdata(), (bit_length >> 5) + 10));
        _N.reset();
        _fingerprint = 0;
        char buf[200];
        gwfft_description(gwdata(), buf);
        _description = buf;
        _transform_length = (int)gwfftlen(gwdata());
    }

    ModelState* GWState::thread_safe_clone()
    {
        GWState* state = new GWState(arithmetic());
        gwclone(&state->handle, &handle);
        state->bit_length = bit_length;
        state->giants.reset(GWGiantsArithmetic::alloc_gwgiants(state->gwdata(), giants->capacity()));
        state->_N.reset(new Giant(N()));
        state->_fingerprint = _fingerprint;
        state->_description = _description;
        state->_transform_length = _transform_length;
        return this;
    }

    void GWState::done()
    {
        ModelState::done();
        mod_gwstate.reset();
        giants.reset();
        _description.clear();
        _transform_length = 0;
        gwdone(&handle);
        gwinit(&handle);
        convert_factor = NULL;
    }

    void GWState::mod(arithmetic::Giant& res)
    {
        if (_factor.empty() || _factor == 1 || res < N())
            return;

        if (!mod_gwstate)
        {
            int thread_count = arithmetic()->thread_count;
            if (arithmetic()->spin_threads > 1)
                arithmetic()->thread_count = 1;
            int mod_type = _arithmetic->force_mod_type;
            _arithmetic->force_mod_type = ModType::Barrett;
            mod_gwstate.reset(new GWState(arithmetic()));
            if (gwdata()->GENERAL_MOD) // recursive mod
                mod_gwstate->setup(square(N()));
            else
                mod_gwstate->setup(N());
            mod_gwstate->_factor = _factor/mod_gwstate->N() + 1;
            _arithmetic->force_mod_type = mod_type;
            arithmetic()->thread_count = thread_count;
        }

        GWArithmetic gw(mod_gwstate.get());
        NumModel X(&gw);
        mod_gwstate->mod(res); // recursive mod
        X = res;
        gw.transform(X, X);
        res = X;
    }

    double GWState::ops()
    {
        return (double)gw_get_fft_count(gwdata())*(gwdata()->GENERAL_MMGW_MOD ? 1.0/7.5 : gwdata()->GENERAL_MOD ? 1.0/6 : 1.0/2);
    }

    void GWState::set_next_ops_carefully(int count)
    {
        gwset_carefully_count(gwdata(), count);
    }

    void ReliableGWArithmetic::set_error_check(bool error_check)
    {
        gwerror_checking(gwdata(), error_check);
    }

    bool ReliableGWArithmetic::had_suspect_ops()
    {
        return gw_get_maxerr(gwdata()) > _max_roundoff;
    }

    void ReliableGWArithmetic::clear_errors()
    {
        gw_clear_maxerr(gwdata());
    }

    GWArithmetic::GWArithmetic(GWState* state) : ModelArithmetic(state)
    {
        _careful = new CarefulGWArithmetic(state);
    }

    GWArithmetic::~GWArithmetic()
    {
        if (_careful != nullptr && (GWArithmetic*)_careful != this)
        {
            delete _careful;
            _careful = nullptr;
        }
    }

    ModelArithmetic* GWArithmetic::carefully()
    {
        return _careful;
    }

    void GWArithmetic::alloc(NumModel& a)
    {
        set_gwnum(gwalloc(gwdata()), a);
    }

    void GWArithmetic::free(NumModel& a)
    {
        gwfree(gwdata(), to_gwnum(a));
        set_gwnum(nullptr, a);
    }

    void GWArithmetic::copy(const NumModel& a, NumModel& res)
    {
        if (&a == &res)
            return;
        if (res.empty())
            res.arithmetic().alloc(res);
        gwcopy(gwdata(), to_gwnum(a), to_gwnum(res));
    }

    void GWArithmetic::move(NumModel&& a, NumModel& res)
    {
        if (&a == &res)
            return;
        if (!res.empty())
            free(res);
        set_gwnum(to_gwnum(a), res);
        set_gwnum(nullptr, a);
    }

    void GWArithmetic::init(int32_t a, NumModel& res)
    {
        dbltogw(gwdata(), a, to_gwnum(res));
    }

    void GWArithmetic::init(const std::string& a, NumModel& res)
    {
        (popg() = a).to_NumModel(res);
    }

    void GWArithmetic::init(const Giant& a, NumModel& res)
    {
        giantstruct g;
        if (a >= 0)
        {
            g.n = (uint32_t*)a.data();
            g.sign = a.size();
            gianttogw(gwdata(), &g, to_gwnum(res));
        }
        else
        {
            Giant tmp(a.arithmetic());
            a.arithmetic().add((Giant&)a, N(), tmp);
            g.n = tmp.data();
            g.sign = tmp.size();
            gianttogw(gwdata(), &g, to_gwnum(res));
        }
    }

    void GWArithmetic::init(const SerializedModel& a, NumModel& res)
    {
        if (a.empty())
            res = 0;
        else
            gwdeserialize(gwdata(), a.data(), (int)a.size(), to_gwnum(res));
    }

    std::string GWArithmetic::to_string(const NumModel& a)
    {
        return (popg() = a).to_string();
    }

    void GWArithmetic::to_Giant(const NumModel& a, Giant& res)
    {
        int capacity = state().giants->capacity();
        res.arithmetic().alloc(res, capacity);
        giantstruct g;
        g.n = (uint32_t*)res.data();
        g.maxsize = res.capacity();
        if (gwtogiant(gwdata(), to_gwnum(a), &g) < 0)
            throw InvalidFFTDataException();
        res.arithmetic().init(res.data(), g.sign, res);
        state().mod(res);
    }

    void GWArithmetic::serialize(const NumModel& a, std::vector<uint32_t>& res)
    {
        int len;
        if (gwserialize(gwdata(), to_gwnum(a), NULL, 0, &len) != GWERROR_MALLOC)
            throw ArithmeticException();
        res.resize((size_t)-len);
        if (gwserialize(gwdata(), to_gwnum(a), res.data(), (int)res.size(), &len) != 0 || res.size() != len)
            throw ArithmeticException();
    }

    void GWArithmetic::transform(NumModel& a, NumModel& res)
    {
        gwfft(gwdata(), to_gwnum(a), to_gwnum(res));
    }

    void GWArithmetic::untransform(NumModel& a, NumModel& res)
    {
        gwunfft(gwdata(), to_gwnum(a), to_gwnum(res));
    }

    int GWArithmetic::cmp(const NumModel& a, const NumModel& b)
    {
        if (&a == &b)
            return 0;
        return state().giants->cmp(popg() = a, popg() = b);
    }

    int GWArithmetic::cmp(const NumModel& a, int32_t b)
    {
        if (b >= 0)
            return state().giants->cmp(popg() = a, b);
        else
            return state().giants->cmp(popg() = a, N() + b);
    }

    int GWArithmetic::cmp(const NumModel& a, const Giant& b)
    {
        return state().giants->cmp(popg() = a, b);
    }

    void GWArithmetic::add(NumModel& a, int32_t b, NumModel& res)
    {
        if (to_gwnum(res) != to_gwnum(a))
            copy(a, res);
        gwsmalladd(gwdata(), b, to_gwnum(res));
    }

    void GWArithmetic::add(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gwadd3o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), options);
    }

    void GWArithmetic::sub(NumModel& a, int32_t b, NumModel& res)
    {
        if (to_gwnum(res) != to_gwnum(a))
            copy(a, res);
        gwsmalladd(gwdata(), -b, to_gwnum(res));
    }

    void GWArithmetic::sub(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gwsub3o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), options);
    }

    void GWArithmetic::neg(NumModel& a, NumModel& res)
    {
        if (to_gwnum(res) != to_gwnum(a))
            copy(a, res);
        gwsmallmul(gwdata(), -1, to_gwnum(res));
    }

    void GWArithmetic::mul(NumModel& a, int32_t b, NumModel& res)
    {
        if (to_gwnum(res) != to_gwnum(a))
            copy(a, res);
        gwsmallmul(gwdata(), b, to_gwnum(res));
    }

    void GWArithmetic::mul(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gwmul3(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), options);
    }

    void GWArithmetic::addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options)
    {
        gwaddsub4o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res1), to_gwnum(res2), options);
    }

    void GWArithmetic::addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        gwaddmul4(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(res), options);
    }

    void GWArithmetic::submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        gwsubmul4(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(res), options);
    }

    void GWArithmetic::muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        gwmuladd4(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(res), options);
    }

    void GWArithmetic::mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        gwmulsub4(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(res), options);
    }

    void GWArithmetic::mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        gwmulmuladd5(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(d), to_gwnum(res), options);
    }

    void GWArithmetic::mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        gwmulmulsub5(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(c), to_gwnum(d), to_gwnum(res), options);
    }

    void GWArithmetic::div(NumModel& a, NumModel& b, NumModel& res)
    {
        NumModel inv_b(a.arithmetic());
        inv_b = (popg() = b).inv(N());
        mul(a, inv_b, res);
    }

    void GWArithmetic::div(NumModel& a, int32_t b, NumModel& res)
    {
        NumModel inv_b(a.arithmetic());
        inv_b = (popg() = b).inv(N());
        mul(a, inv_b, res);
    }

    void GWArithmetic::gcd(NumModel& a, NumModel& b, NumModel& res)
    {
        res = (popg() = a).gcd(popg() = b);
    }

    void GWArithmetic::inv(NumModel& a, NumModel& n, NumModel& res)
    {
        res = (popg() = a).inv(popg() = n);
    }

    void GWArithmetic::inv(NumModel& a, NumModel& res)
    {
        res = (popg() = a).inv(N());
    }

    void GWArithmetic::mod(NumModel& a, NumModel& b, NumModel& res)
    {
        res = ((popg() = a) %= (popg() = b));
    }

    /*const NumModelWrapper GWArithmetic::wrap(gwnum a)
    {
        return NumModelWrapper(*this, a);
    }*/

    void CarefulGWArithmetic::add(NumModel& a, int32_t b, NumModel& res)
    {
        NumModel tmp(this);
        tmp = b;
        untransform(a, a);
        gwadd3o(gwdata(), to_gwnum(a), to_gwnum(tmp), to_gwnum(res), GWADD_FORCE_NORMALIZE);
    }

    void CarefulGWArithmetic::sub(NumModel& a, int32_t b, NumModel& res)
    {
        NumModel tmp(this);
        tmp = b;
        untransform(a, a);
        gwsub3o(gwdata(), to_gwnum(a), to_gwnum(tmp), to_gwnum(res), GWADD_FORCE_NORMALIZE);
    }

    void CarefulGWArithmetic::add(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        untransform(a, a);
        untransform(b, b);
        gwadd3o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), GWADD_FORCE_NORMALIZE);
    }

    void CarefulGWArithmetic::sub(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        untransform(a, a);
        untransform(b, b);
        gwsub3o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), GWADD_FORCE_NORMALIZE);
    }

    void CarefulGWArithmetic::mul(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gwmul3_carefully(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res), options & (GWMUL_ADDINCONST | GWMUL_MULBYCONST));
    }

    void CarefulGWArithmetic::addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options)
    {
        untransform(a, a);
        untransform(b, b);
        gwaddsub4o(gwdata(), to_gwnum(a), to_gwnum(b), to_gwnum(res1), to_gwnum(res2), GWADD_FORCE_NORMALIZE);
    }

    void CarefulGWArithmetic::addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (to_gwnum(c) == to_gwnum(res))
        {
            NumModel tmp = c;
            add(a, b, res);
            mul(res, tmp, res, options);
        }
        else
        {
            add(a, b, res);
            mul(res, c, res, options);
        }
    }

    void CarefulGWArithmetic::submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (to_gwnum(c) == to_gwnum(res))
        {
            NumModel tmp = c;
            sub(a, b, res);
            mul(res, tmp, res, options);
        }
        else
        {
            sub(a, b, res);
            mul(res, c, res, options);
        }
    }

    void CarefulGWArithmetic::muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (to_gwnum(c) == to_gwnum(res) || (options & GWMUL_MULBYCONST))
        {
            NumModel tmp(this);
            untransform(c, tmp);
            if (options & GWMUL_MULBYCONST)
                gwsmallmul(gwdata(), state().const_mulby(), to_gwnum(tmp));
            mul(a, b, res, options);
            add(res, tmp, res);
        }
        else
        {
            mul(a, b, res, options);
            add(res, c, res);
        }
    }

    void CarefulGWArithmetic::mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (to_gwnum(c) == to_gwnum(res) || (options & GWMUL_MULBYCONST))
        {
            NumModel tmp(this);
            untransform(c, tmp);
            if (options & GWMUL_MULBYCONST)
                gwsmallmul(gwdata(), state().const_mulby(), to_gwnum(tmp));
            mul(a, b, res, options);
            sub(res, tmp, res);
        }
        else
        {
            mul(a, b, res, options);
            sub(res, c, res);
        }
    }

    void CarefulGWArithmetic::mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        NumModel tmp(this);
        mul(c, d, tmp, options & (~GWMUL_ADDINCONST));
        mul(a, b, res, options);
        add(res, tmp, res);
    }

    void CarefulGWArithmetic::mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        NumModel tmp(this);
        mul(c, d, tmp, options & (~GWMUL_ADDINCONST));
        mul(a, b, res, options);
        sub(res, tmp, res);
    }
}

int gwconvert(
    gwhandle *gwdata_s,	/* Handle initialized by gwsetup */
    gwhandle *gwdata_d,	/* Handle initialized by gwsetup */
    gwnum	s,
    gwnum	d)
{
    int	err_code;
    unsigned long limit;

    ASSERTG(gwdata_s->k == gwdata_d->k && gwdata_s->b == gwdata_d->b && gwdata_s->c == gwdata_d->c);

    /* Make sure data is not FFTed.  Caller should really try to avoid this scenario. */

    if (FFT_state(s) != NOT_FFTed) gwunfft(gwdata_s, s, s);

    /* Initialize the header */

    unnorms(d) = 0.0f;						/* Unnormalized adds count */
    *(uint32_t *)((char*)d - 28) = 0;					/* Has-been-pre-ffted flag */
    *(double *)((char*)d - 16) = 0.0;
    *(double *)((char*)d - 24) = 0.0;


    /* If this is a general-purpose mod, then only convert the needed words */
    /* which will be less than half the FFT length.  If this is a zero padded */
    /* FFT, then only convert a little more than half of the FFT data words. */
    /* For a DWT, convert all the FFT data. */

    if (gwdata_s->GENERAL_MOD) limit = gwdata_s->GW_GEN_MOD_MAX + 3;
    else if (gwdata_s->ZERO_PADDED_FFT) limit = gwdata_s->FFTLEN / 2 + 4;
    else limit = gwdata_s->FFTLEN;

    /* GENERAL_MOD has some strange cases we must handle.  In particular the */
    /* last fft word translated can be 2^bits and the next word could be -1, */
    /* this must be translated into zero, zero. */

    if (gwdata_s->GENERAL_MOD) {
        long	val, prev_val;
        while (limit < gwdata_s->FFTLEN) {
            err_code = get_fft_value(gwdata_s, s, limit, &val);
            if (err_code) return (err_code);
            if (val == -1 || val == 0) break;
            limit++;
            ASSERTG(limit <= gwdata_s->FFTLEN / 2 + 2);
            if (limit > gwdata_s->FFTLEN / 2 + 2) return (GWERROR_INTERNAL + 9);
        }
        while (limit > 1) {		/* Find top word */
            err_code = get_fft_value(gwdata_s, s, limit-1, &prev_val);
            if (err_code) return (err_code);
            if (val != prev_val || val < -1 || val > 0) break;
            limit--;
        }
        limit++;
    }

    /* If base is 2 we can simply copy the bits out of each FFT word */

    if (gwdata_s->b == 2) {
        long val;
        int64_t value;
        unsigned long i_s;
        unsigned long i_d, limit_d;
        int	bits_in_value, bits, bits1, bits2;
        long mask1, mask2, mask1i, mask2i;

        // Figure out how many FFT words we will need to set
        limit_d = gwdata_d->FFTLEN;
        if (gwdata_d->ZERO_PADDED_FFT && limit_d > gwdata_d->FFTLEN / 2 + 4) limit_d = gwdata_d->FFTLEN / 2 + 4;

        bits1 = (int)gwdata_d->NUM_B_PER_SMALL_WORD;
        bits2 = bits1 + 1;
        mask1 = (1L << bits1) - 1;
        mask2 = (1L << bits2) - 1;
        mask1i = ~mask1;
        mask2i = ~mask2;

        /* Collect bits until we have all of them */

        value = 0;
        bits_in_value = 0;
        i_d = 0;

        for (i_s = 0; i_s < limit; i_s++) {
            err_code = get_fft_value(gwdata_s, s, i_s, &val);
            if (err_code) return (err_code);
            bits = (int)gwdata_s->NUM_B_PER_SMALL_WORD;
            if (is_big_word(gwdata_s, i_s)) bits++;
            value += (int64_t)val << bits_in_value;
            bits_in_value += bits;

            for (; i_d < limit_d; i_d++) {
                if (i_d == limit_d - 1) {
                    if (i_s < limit - 1) break;
                    val = (long)value;
                }
                else {
                    int	big_word;
                    big_word = is_big_word(gwdata_d, i_d);
                    bits = big_word ? bits2 : bits1;
                    if (i_s < limit - 1 && bits > bits_in_value) break;
                    if (value >= 0)
                        val = (long)value & (big_word ? mask2 : mask1);
                    else {
                        val = (long)value | (big_word ? mask2i : mask1i);
                        value -= val;
                    }
                }
                set_fft_value(gwdata_d, d, i_d, val);
                value >>= bits;
                bits_in_value -= bits;
            }
        }

        /* Clear the upper words */

        for (; i_d < gwdata_d->FFTLEN; i_d++) {
            set_fft_value(gwdata_d, d, i_d, 0);
        }
    }

    /* Otherwise (base is not 2) we must do a radix conversion */

    else {
        //err_code = nonbase2_gwtogiant(gwdata, gg, v);
        //if (err_code) return (err_code);
        return -1;
    }

    /* Return success */

    gwdata_s->read_count += 1;
    gwdata_d->write_count += 1;
    return (0);
}

#define GWSERIALIZE_HEADER_SIZE 6
#define GWSERIALIZE_FLAG_IRRATIONAL 1
#define GWSERIALIZE_FLAG_GENERALMOD 2
#define GWSERIALIZE_FLAG_MMGW_MOD 4

int gwserialize(
    gwhandle *gwdata,  /* Handle initialized by gwsetup */
    gwnum gg,          /* Source gwnum */
    uint32_t *array,   /* Array to contain the serialized value */
    int arraylen,	   /* Maximum size of the array */
    int *arrayused)    /* Size of the serialized value */
{
    int	err_code;
    unsigned long limit;

/* Make sure data is not FFTed.  Caller should really try to avoid this scenario. */

	if (FFT_state (gg) != NOT_FFTed) gwunfft (gwdata, gg, gg);

/* Set result to zero in case of error.  If caller does not check the returned error code */
/* a result value of zero is less likely to cause problems/crashes. */

    *arrayused = 0;

/* If this is a general-purpose mod, then only convert the needed words */
/* which will be less than half the FFT length.  If this is a zero padded */
/* FFT, then only convert a little more than half of the FFT data words. */
/* For a DWT, convert all the FFT data. */

	if (gwdata->GENERAL_MOD) limit = gwdata->GW_GEN_MOD_MAX + 3;
    //else if (gwdata->GENERAL_MMGW_MOD) limit = 2*gwdata->FFTLEN;
    else if (gwdata->ZERO_PADDED_FFT) limit = gwdata->FFTLEN / 2 + 4;
	else limit = gwdata->FFTLEN;

/* GENERAL_MOD has some strange cases we must handle.  In particular the */
/* last fft word translated can be 2^bits and the next word could be -1, */
/* this must be translated into zero, zero. */

	if (gwdata->GENERAL_MOD) {
		long	val, prev_val;
		while (limit < gwdata->FFTLEN) {
			err_code = get_fft_value (gwdata, gg, limit, &val);
			if (err_code) return (err_code);
			if (val == -1 || val == 0) break;
			limit++;
			ASSERTG (limit <= gwdata->FFTLEN / 2 + 2);
			if (limit > gwdata->FFTLEN / 2 + 2) return (GWERROR_INTERNAL + 9);
		}
		while (limit > 1) {		/* Find top word */
			err_code = get_fft_value (gwdata, gg, limit-1, &prev_val);
			if (err_code) return (err_code);
			if (val != prev_val || val < -1 || val > 0) break;
			limit--;
		}
		limit++;
	}

    if ((int)limit + GWSERIALIZE_HEADER_SIZE > arraylen)
    {
        *arrayused = -((int)limit + GWSERIALIZE_HEADER_SIZE);
        return GWERROR_MALLOC;
    }

    array[0] = 0;
    array[1] = 0;
    array[2] = 0;
    array[3] = 0;
    array[4] = 0;
    array[5] = 0;

    int32_t val;
    unsigned long i;
    gwiter iter;
    for (i = 0, gwiter_init_zero(gwdata, &iter, gg); i < limit; i++, gwiter_next(&iter))
    {
        /*if (gwdata->GENERAL_MMGW_MOD && i == gwdata->FFTLEN)
            gwiter_init_zero(gwdata->negacyclic_gwdata, &iter, negacyclic_gwnum(gwdata, gg));*/
        err_code = gwiter_get_fft_value(&iter, &val);
        if (err_code) return (err_code);
        if (!gwdata->RATIONAL_FFT)
        {
            val <<= 1;
            if (gwiter_is_big_word(&iter))
                val |= 1;
        }
        array[i + GWSERIALIZE_HEADER_SIZE] = (uint32_t)val;
    }

    uint8_t* header = (uint8_t*)array;
    if (!gwdata->RATIONAL_FFT)
        header[0] |= GWSERIALIZE_FLAG_IRRATIONAL;
    if (gwdata->GENERAL_MOD)
        header[0] |= GWSERIALIZE_FLAG_GENERALMOD;
    if (gwdata->GENERAL_MMGW_MOD)
        header[0] |= GWSERIALIZE_FLAG_MMGW_MOD;
    header[1] = (uint8_t)gwdata->NUM_B_PER_SMALL_WORD;
    array[1] = (uint32_t)gwdata->b;
    array[2] = (uint32_t)gwdata->FFTLEN;
    array[3] = (uint32_t)(gwdata->GENERAL_MMGW_MOD ? gwdata->n : limit);
    *(uint64_t*)(array + 4) = (uint64_t)gwdata->k;
    *arrayused = (int)limit + GWSERIALIZE_HEADER_SIZE;

/* Return success */

	gwdata->read_count += 1;
	return (0);
}

void gwdeserialize(
    gwhandle *gwdata,	    /* Handle initialized by gwsetup */
    const uint32_t *array,  /* Array containing the binary value */
    int arraylen,	        /* Length of the array */
    gwnum g)	    	    /* Destination gwnum */
{
    unsigned long i, limit;
    int32_t val;
    gwiter iter;
    uint8_t* header = (uint8_t*)array;

    ASSERTG(arraylen >= GWSERIALIZE_HEADER_SIZE && array[2] != 0);

    limit = (header[0] & GWSERIALIZE_FLAG_MMGW_MOD) ? array[2] : array[3];

    if (!gwdata->RATIONAL_FFT == ((header[0] & GWSERIALIZE_FLAG_IRRATIONAL) != 0) &&
        gwdata->GENERAL_MOD == ((header[0] & GWSERIALIZE_FLAG_GENERALMOD) != 0) &&
        gwdata->GENERAL_MMGW_MOD == ((header[0] & GWSERIALIZE_FLAG_MMGW_MOD) != 0) &&
        gwdata->NUM_B_PER_SMALL_WORD == header[1] &&
        gwdata->b == array[1] &&
        gwdata->FFTLEN == array[2] &&
        (!gwdata->GENERAL_MMGW_MOD || gwdata->n == array[3]))
    {
        for (i = 0, gwiter_init_write_only(gwdata, &iter, g); i < limit; i++, gwiter_next(&iter))
        {
            /*if (gwdata->GENERAL_MMGW_MOD && i == gwdata->FFTLEN)
                gwiter_init_write_only(gwdata->negacyclic_gwdata, &iter, negacyclic_gwnum(gwdata, g));*/
            val = (int32_t)array[i + GWSERIALIZE_HEADER_SIZE];
            if ((header[0] & GWSERIALIZE_FLAG_IRRATIONAL))
            {
                ASSERTG(((val & 1) != 0) == gwiter_is_big_word(&iter));
                val >>= 1;
            }
            gwiter_set_fft_value(&iter, val);
        }

/* Clear the upper words */

		for ( ; i < gwdata->FFTLEN; i++, gwiter_next(&iter))
            gwiter_set_fft_value(&iter, 0);
    }

    else if (gwdata->b == array[1] && gwdata->FFTLEN < array[2] &&
             (gwdata->GENERAL_MOD != 0) == ((header[0] & GWSERIALIZE_FLAG_GENERALMOD) != 0) &&
             (gwdata->GENERAL_MMGW_MOD != 0) == ((header[0] & GWSERIALIZE_FLAG_MMGW_MOD) != 0))
        throw arithmetic::ArithmeticException("Can't deserialize to smaller transform.");

    else if (gwdata->b == array[1])
    {
        std::vector<int64_t> pow;
        int64_t value;
        int	bs_in_value, bs;
        unsigned long i_d, limit_d;
        bool more_data;

        pow.push_back(1);
        pow.push_back(gwdata->b);
        value = 0;
        bs_in_value = 0;
        i_d = 0;

        // Figure out how many FFT words we will need to set

        if (gwdata->GENERAL_MOD) limit_d = gwdata->GW_GEN_MOD_MAX + 3;
        //else if (gwdata->GENERAL_MMGW_MOD) limit_d = 2*gwdata->FFTLEN;
        else if (gwdata->ZERO_PADDED_FFT) limit_d = gwdata->FFTLEN / 2 + 4;
        else limit_d = gwdata->FFTLEN;

        /* Collect bs until we have all of them */

        gwiter_init_write_only(gwdata, &iter, g);
        for (i = 0; i < limit; i++)
        {
            bs = header[1];
            val = (int32_t)array[i + GWSERIALIZE_HEADER_SIZE];
            if ((header[0] & GWSERIALIZE_FLAG_IRRATIONAL))
            {
                if ((val & 1))
                    bs++;
                val >>= 1;
            }
            while (pow.size() <= bs_in_value)
                pow.push_back(pow.back()*gwdata->b);
            value += val*pow[bs_in_value];
            bs_in_value += bs;
            more_data = /*(!gwdata->GENERAL_MMGW_MOD || i != array[2] - 1) &&*/ i != limit - 1;

            for (; i_d < limit_d; i_d++, gwiter_next(&iter)) {
                /*if (gwdata->GENERAL_MMGW_MOD && i_d == gwdata->FFTLEN - 1)
                {
                    if (more_data)
                        break;
                    val = (int32_t)value;
                    value = 0;
                    bs_in_value = 0;
                    gwiter_set_fft_value(&iter, val);
                    i_d++;
                    gwiter_init_write_only(gwdata->negacyclic_gwdata, &iter, negacyclic_gwnum(gwdata, g));
                    break;
                }
                else*/ if (i_d == limit_d - 1) {
                    if (more_data) break;
                    val = (int32_t)value;
                }
                else {
                    bs = (int)gwdata->NUM_B_PER_SMALL_WORD;
                    if (gwiter_is_big_word(&iter))
                        bs++;
                    if (more_data && bs > bs_in_value) break;
                    while (pow.size() <= bs)
                        pow.push_back(pow.back()*gwdata->b);
                    val = (int32_t)(value%pow[bs]);
                    value /= pow[bs];
                    if (val > pow[bs]/2)
                    {
                        val -= (int32_t)pow[bs];
                        value++;
                    }
                    else if (val < -pow[bs]/2)
                    {
                        val += (int32_t)pow[bs];
                        value--;
                    }
                    bs_in_value -= bs;
                }
                gwiter_set_fft_value(&iter, val);
            }
        }

        /* Clear the upper words */

        for (; i_d < gwdata->FFTLEN; i_d++, gwiter_next(&iter)) {
            gwiter_set_fft_value(&iter, 0);
        }

        if (gwdata->GENERAL_MOD && ((header[0] & GWSERIALIZE_FLAG_GENERALMOD) == 0) && *(uint64_t*)(array + 4) > 1)
        {
            if ((double)*(uint64_t*)(array + 4) < GWSMALLMUL_MAX)
                gwsmallmul(gwdata, (double)*(uint64_t*)(array + 4), g);
            else
            {
                if (convert_factor == NULL)
                {
                    convert_factor = gwalloc(gwdata);
                    binarytogw(gwdata, array + 4, 2, convert_factor);
                }
                gwmul3_carefully(gwdata, g, convert_factor, g, 0);
            }
        }

        if (!gwdata->GENERAL_MOD && ((header[0] & GWSERIALIZE_FLAG_GENERALMOD) != 0) && gwdata->k > 1.0)
        {
            if (convert_factor == NULL)
            {
                giant Nalloc = NULL;
                giant N = gwdata->GW_MODULUS;
                if (N == NULL)
                {
                    Nalloc = popg(&gwdata->gdata, ((int)gwdata->bit_length >> 5) + 2);
                    N = Nalloc;
                    ultog(gwdata->b, N);
                    power(N, (int)gwdata->n);
                    dblmulg(gwdata->k, N);
                    iaddg(gwdata->c, N);
                }
                giant invK = popg(&gwdata->gdata, ((int)gwdata->bit_length >> 5) + 2);
                dbltog(gwdata->k, invK);
                invg(N, invK);

                convert_factor = gwalloc(gwdata);
                gianttogw(gwdata, invK, convert_factor);

                if (Nalloc != NULL)
                    pushg(&gwdata->gdata, 1);
                pushg(&gwdata->gdata, 1);
            }

            gwmul3_carefully(gwdata, g, convert_factor, g, 0);
        }


        if (gwdata->GENERAL_MMGW_MOD && ((header[0] & GWSERIALIZE_FLAG_MMGW_MOD) == 0))
        {
            gwmul3_carefully(gwdata, g, gwdata->R2_4, g, 0);
            if (*(uint64_t*)(array + 4) > 1)
            {
                if ((double)*(uint64_t*)(array + 4) < GWSMALLMUL_MAX)
                    gwsmallmul(gwdata, (double)*(uint64_t*)(array + 4), g);
                else
                {
                    if (convert_factor == NULL)
                    {
                        convert_factor = gwalloc(gwdata);
                        binarytogw(gwdata, array + 4, 2, convert_factor);
                    }
                    gwmul3_carefully(gwdata, g, convert_factor, g, 0);
                }
            }
        }

        if (((header[0] & GWSERIALIZE_FLAG_MMGW_MOD) != 0) &&
            (!gwdata->GENERAL_MMGW_MOD || (gwdata->GENERAL_MMGW_MOD && gwdata->n != array[3])))
        {
            if (convert_factor == NULL)
            {
                giant Nalloc = NULL;
                giant N = gwdata->GW_MODULUS;
                if (N == NULL)
                {
                    Nalloc = popg(&gwdata->gdata, ((int)gwdata->bit_length >> 5) + 2);
                    N = Nalloc;
                    ultog((uint32_t)gwdata->b, N);
                    power(N, (int)gwdata->n);
                    dblmulg(gwdata->k, N);
                    iaddg(gwdata->c, N);
                }
                giant Rold = allocgiant((array[3] >> 5) + 4);
                itog(1, Rold);
                gshiftleft(array[3], Rold);
                sladdg(-1, Rold);
                dblmulg(gwdata->k, Rold);
                invg(N, Rold);

                convert_factor = gwalloc(gwdata);
                if (!gwdata->GENERAL_MMGW_MOD)
                {
                    dblmulg(2, Rold);
                    modg(N, Rold);
                    gianttogw(gwdata, Rold, convert_factor);
                }
                if (gwdata->GENERAL_MMGW_MOD && gwdata->n != array[3])
                {
                    giant R = allocgiant(((int)((array[3] > gwdata->n ? array[3] : gwdata->n) + gwdata->n) >> 5) + 2);
                    itog(1, R);
                    gshiftleft((int)gwdata->n, R);
                    sladdg(-1, R);
                    squareg(R);
                    if (R->n[0] & 1)
                        addg(N, R);
                    gshiftright(1, R);
                    modg(N, R);
                    mulg(Rold, R);
                    modg(N, R);
                    gianttogw(gwdata->negacyclic_gwdata, R, convert_factor);
                    free(R);
                }

                if (Nalloc != NULL)
                    pushg(&gwdata->gdata, 1);
                free(Rold);
            }

            gwmul3_carefully(gwdata, g, convert_factor, g, 0);
        }
    }

    else // Radix conversion is necessary
        throw arithmetic::ArithmeticException("Can't deserialize.");

    /* Clear various flags, update counts */

    unnorms(g) = 0.0f;		/* Set unnormalized add counter */
    FFT_state(g) = NOT_FFTed;	/* Clear has been completely/partially FFTed flag */
    gwdata->write_count += 1;
}
