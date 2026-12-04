
#include <stdlib.h>
#include "arith_ref.h"
#ifdef GMP
#include <gmp.h>
#endif

namespace arithmetic
{
    bool refInit()
    {
#ifdef GMP
        Arithmetic::arithmetics().emplace_back(new ArithmeticGMP());
#endif
        return true;
    }
    bool refInited = refInit();

#ifdef GMP
    ModelState* ArithmeticGMP::create_state()
    {
        return new GMPModelState(this);
    }

    void GMPModelState::setup(uint64_t k, uint64_t b, uint64_t n, int64_t c)
    {
        Giant tmp;
        tmp.arithmetic().init((uint32_t*)&k, 2, tmp);
        tmp = tmp*power((Giant() = (uint32_t)b), (uint32_t)n) + c;
        _N.reset(new Giant(std::move(tmp)));
        _fingerprint = *_N%3417905339UL;
        if (!_known_factors.empty() && _known_factors > 1 && *_N%_known_factors != 0)
            throw ArithmeticException();
        if (!_known_factors.empty() && _known_factors > 1)
            *_N /= _known_factors;
        _description = "GMP multiplication";
        _transform_length = 0;
    }

    void GMPModelState::setup(const Giant& g)
    {
        _N.reset(new Giant());
        *_N = g;
        _fingerprint = *_N%3417905339UL;
        _description = "GMP multiplication";
        _transform_length = 0;
    }

    ModelArithmetic* GMPModelState::create_arithmetic()
    {
        return new GMPModelArithmetic(this);
    }

    GMPModelArithmetic::GMPModelArithmetic(GMPModelState* state) : ModelArithmetic(state)
    {
    }

    GMPModelArithmetic::~GMPModelArithmetic()
    {
    }

    // Essential part

    void GMPModelArithmetic::alloc(NumModel& a)
    {
        if (pool().empty())
            set_giant(new Giant(gmp()), a);
        else
        {
            set_giant(pool().top().release(), a);
            pool().pop();
        }
    }

    void GMPModelArithmetic::free(NumModel& a)
    {
        if (!a.empty())
            pool().emplace(&to_giant(a));
        set_giant(nullptr, a);
    }

    void GMPModelArithmetic::copy(const NumModel& a, NumModel& res)
    {
        if (&a == &res)
            return;
        if (res.empty())
            res.arithmetic().alloc(res);
        to_giant(res) = to_giant(a);
    }

    void GMPModelArithmetic::move(NumModel&& a, NumModel& res)
    {
        if (&a == &res)
            return;
        if (!res.empty())
            free(res);
        set_giant(&to_giant(a), res);
        set_giant(nullptr, a);
    }

    void GMPModelArithmetic::init(int32_t a, NumModel& res)
    {
        to_giant(res) = a;
    }

    void GMPModelArithmetic::init(const std::string& a, NumModel& res)
    {
        to_giant(res) = a;
    }

    void GMPModelArithmetic::init(const Giant& a, NumModel& res)
    {
        to_giant(res) = a;
    }

    void GMPModelArithmetic::init(const SerializedModel& a, NumModel& res)
    {
        gmp().init(a.data(), (int)a.size(), to_giant(res));
    }

    std::string GMPModelArithmetic::to_string(const NumModel& a)
    {
        return to_giant(a).to_string();
    }

    void GMPModelArithmetic::to_Giant(const NumModel& a, Giant& res)
    {
        res = to_giant(a);
    }

    void GMPModelArithmetic::serialize(const NumModel& a, std::vector<uint32_t>& res)
    {
        res.clear();
        res.insert(res.end(), to_giant(a).data(), to_giant(a).data() + to_giant(a).size());
    }

    void GMPModelArithmetic::transform(NumModel& a, NumModel& res)
    {
        res = a;
    }

    void GMPModelArithmetic::untransform(NumModel& a, NumModel& res)
    {
        res = a;
    }

    int GMPModelArithmetic::cmp(const NumModel& a, const NumModel& b)
    {
        return gmp().cmp(to_giant(a), to_giant(b));
    }

    int GMPModelArithmetic::cmp(const NumModel& a, int32_t b)
    {
        if (b >= 0)
            return gmp().cmp(to_giant(a), b);
        else
            return gmp().cmp(to_giant(a), N() + b);
    }

    int GMPModelArithmetic::cmp(const NumModel& a, const Giant& b)
    {
        return gmp().cmp(to_giant(a), b);
    }

    // Operations

    void GMPModelArithmetic::add(NumModel& a, int32_t b, NumModel& res)
    {
        gmp().add(to_giant(a), b, to_giant(res));
        if (to_giant(res) > N())
            gmp().sub(to_giant(res), N(), to_giant(res));
    }

    void GMPModelArithmetic::add(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gmp().add(to_giant(a), to_giant(b), to_giant(res));
        if (to_giant(res) > N())
            gmp().sub(to_giant(res), N(), to_giant(res));
    }

    void GMPModelArithmetic::sub(NumModel& a, int32_t b, NumModel& res)
    {
        gmp().sub(to_giant(a), b, to_giant(res));
        if (to_giant(res) < 0)
            gmp().add(to_giant(res), N(), to_giant(res));
    }

    void GMPModelArithmetic::sub(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gmp().sub(to_giant(a), to_giant(b), to_giant(res));
        if (to_giant(res) < 0)
            gmp().add(to_giant(res), N(), to_giant(res));
    }

    void GMPModelArithmetic::neg(NumModel& a, NumModel& res)
    {
        gmp().sub(to_giant(a), N(), to_giant(res));
        gmp().neg(to_giant(res), to_giant(res));
    }

    void GMPModelArithmetic::mul(NumModel& a, int32_t b, NumModel& res)
    {
        gmp().mul(to_giant(a), b, to_giant(res));
        gmp().mod(to_giant(res), N(), to_giant(res));
    }

    void GMPModelArithmetic::mul(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        gmp().mul(to_giant(a), to_giant(b), to_giant(res));
        if ((options & ModelFlags::CONST_ADDIN) && state().const_addin() != 0)
            gmp().add(to_giant(res), state().const_addin(), to_giant(res));
        if ((options & ModelFlags::CONST_MULBY) && state().const_mulby() != 0)
            gmp().mul(to_giant(res), state().const_mulby(), to_giant(res));
        if ((options & ModelFlags::CONST_ADDIN) && state().const_postaddin() != 0)
            gmp().add(to_giant(res), state().const_postaddin(), to_giant(res));
        gmp().mod(to_giant(res), N(), to_giant(res));
        state()._op_count++;
    }

    // Optional part

    void GMPModelArithmetic::div(NumModel& a, NumModel& b, NumModel& res)
    {
        NumModel inv_b(a.arithmetic());
        (to_giant(inv_b) = b).inv(N());
        mul(a, inv_b, res);
    }

    void GMPModelArithmetic::div(NumModel& a, int32_t b, NumModel& res)
    {
        NumModel inv_b(a.arithmetic());
        (to_giant(inv_b) = b).inv(N());
        mul(a, inv_b, res);
    }

    void GMPModelArithmetic::gcd(NumModel& a, NumModel& b, NumModel& res)
    {
        gmp().gcd(to_giant(a), to_giant(b), to_giant(res));
    }

    void GMPModelArithmetic::inv(NumModel& a, NumModel& n, NumModel& res)
    {
        gmp().inv(to_giant(a), to_giant(n), to_giant(res));
    }

    void GMPModelArithmetic::inv(NumModel& a, NumModel& res)
    {
        gmp().inv(to_giant(a), N(), to_giant(res));
    }

    void GMPModelArithmetic::mod(NumModel& a, NumModel& b, NumModel& res)
    {
        gmp().mod(to_giant(a), to_giant(b), to_giant(res));
    }
#endif

}
