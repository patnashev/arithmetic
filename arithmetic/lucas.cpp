
#include <stdlib.h>
#include "lucas.h"
#include "exception.h"

namespace arithmetic
{
    void LucasVArithmetic::copy(const LucasV& a, LucasV& res)
    {
        res.V() = a.V();
        res._parity = a._parity;
    }

    void LucasVArithmetic::move(LucasV&& a, LucasV& res)
    {
        res._V = std::move(a._V);
        res._parity = a._parity;
    }

    void LucasVArithmetic::init(LucasV& res)
    {
        res.V() = 2;
        res._parity = false;
    }

    void LucasVArithmetic::init(const NumModel& a, LucasV& res)
    {
        res.V() = a;
        res._parity = true;
    }

    void LucasVArithmetic::init(const NumModel& a, bool parity, LucasV& res)
    {
        res.V() = a;
        res._parity = parity;
    }

    void LucasVArithmetic::add(LucasV& a, LucasV& b, LucasV& a_minus_b, LucasV& res)
    {
        add(a, b, a_minus_b, res, ModelFlags::START_NEXT_TRANSFORM);
    }

    void LucasVArithmetic::add(LucasV& a, LucasV& b, LucasV& a_minus_b, LucasV& res, int options)
    {
        if (negativeQ() && b.parity())
            model()->muladd(a.V(), b.V(), a_minus_b.V(), res.V(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | options);
        else
            model()->mulsub(a.V(), b.V(), a_minus_b.V(), res.V(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | options);
        res._parity = (a.parity() != b.parity());
    }

    void LucasVArithmetic::add(LucasV& a, LucasV& b, int a_minus_b, LucasV& res, int options)
    {
        model()->state()->set_const_addin(negativeQ() && b.parity() ? a_minus_b : -a_minus_b);
        model()->mul(a.V(), b.V(), res.V(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::CONST_ADDIN | options);
        res._parity = (a.parity() != b.parity());
    }

    void LucasVArithmetic::dbl(LucasV& a, LucasV& res)
    {
        dbl(a, res, ModelFlags::START_NEXT_TRANSFORM);
    }

    void LucasVArithmetic::dbl(LucasV& a, LucasV& res, int options)
    {
        model()->state()->set_const_addin(negativeQ() && a.parity() ? 2 : -2);
        model()->mul(a.V(), a.V(), res.V(), ModelFlags::ARG1_TRANSFORM | ModelFlags::CONST_ADDIN | options);
        res._parity = false;
    }

    void LucasVArithmetic::optimize(LucasV& a)
    {
        if (!model()->is_careful())
            model()->transform_for_fma(a.V(), a.V());
    }

    void LucasUVArithmetic::copy(const LucasUV& a, LucasUV& res)
    {
        res.U() = a.U();
        res.V() = a.V();
        if (a._DU)
        {
            if (!res._DU)
                res._DU.reset(new NumModel(model()));
            *res._DU = *a._DU;
        }
        else
            res._DU.reset();
        res._parity = a._parity;
    }

    void LucasUVArithmetic::move(LucasUV&& a, LucasUV& res)
    {
        res._U = std::move(a._U);
        res._V = std::move(a._V);
        res._DU = std::move(a._DU);
        res._parity = a._parity;
    }

    void LucasUVArithmetic::init(LucasUV& res)
    {
        res.U() = 0;
        res.V() = 1;
        res._DU.reset();
        res._parity = false;
    }

    void LucasUVArithmetic::init(NumModel& P, LucasUV& res)
    {
        if (!_half)
        {
            _half.reset(new NumModel(model()));
            *_half = ((model()->N() + 1) >> 1);
        }
        res.U() = *_half;
        model()->mul(P, *_half, res.V(), ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM);
        res._DU.reset();
        res._parity = true;
    }

    void LucasUVArithmetic::init(NumModel& U, NumModel& V, bool parity, LucasUV& res)
    {
        init(U, V, parity, false, res);
    }

    void LucasUVArithmetic::init(NumModel& U, NumModel& V, bool parity, bool halved, LucasUV& res)
    {
        if (halved)
        {
            res.U() = U;
            res.V() = V;
        }
        else
        {
            if (!_half)
            {
                _half.reset(new NumModel(model()));
                *_half = ((model()->N() + 1) >> 1);
            }
            model()->mul(U, *_half, res.U(), ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM);
            model()->mul(V, *_half, res.V(), ModelFlags::START_NEXT_TRANSFORM);
        }
        res._DU.reset();
        res._parity = parity;
    }

    void LucasUVArithmetic::init_small(int index, LucasUV& res)
    {
        if (!_D && abs(index) >= _UV_small.size())
            throw ArithmeticException();
        if (_D && abs(index) > 1)
            throw ArithmeticException();

        if (index == 0)
        {
            init(res);
            return;
        }
        if (_D)
        {
            if (!_half)
            {
                _half.reset(new NumModel(model()));
                *_half = ((model()->N() + 1) >> 1);
            }
            if (index > 0 || negativeQ())
                res.U() = *_half;
            else
                res.U() = ((model()->N() - 1) >> 1);
            model()->state()->set_const_mulby(-1);
            model()->mul(*_P, *_half, res.V(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM | ModelFlags::CONST_MULBY_IF(index < 0 && negativeQ()));
            res._DU.reset();
            res._parity = true;
            return;
        }

        int U = _UV_small[abs(index)].U;
        int V = _UV_small[abs(index)].V;
        int DU = _UV_small[abs(index)].DU;
        if (index < 0)
        {
            if (negativeQ() && (index & 1))
                V = -V;
            else
            {
                U = -U;
                DU = -DU;
            }
        }
        if (U & 1)
        {
            res.U() = U > 0 ? ((model()->N() + 1) >> 1) : ((model()->N() - 1) >> 1);
            model()->mul(res.U(), abs(U), res.U());
        }
        else
            res.U() = U/2;
        if (V & 1)
        {
            res.V() = V > 0 ? ((model()->N() + 1) >> 1) : ((model()->N() - 1) >> 1);
            model()->mul(res.V(), abs(V), res.V());
        }
        else
            res.V() = V/2;
        if (!res._DU)
            res._DU.reset(new NumModel(model()));
        if (DU & 1)
        {
            *res._DU = DU > 0 ? ((model()->N() + 1) >> 1) : ((model()->N() - 1) >> 1);
            model()->mul(*res._DU, abs(DU), *res._DU);
        }
        else
            *res._DU = DU/2;
        res._parity = (index & 1);
    }

    void LucasUVArithmetic::init(LucasV& Vn, LucasV& Vn1, LucasUV& res)
    {
        if (!_half)
        {
            _half.reset(new NumModel(model()));
            *_half = ((model()->N() + 1) >> 1);
        }
        model()->mul(Vn.V(), *_half, res.V(), ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM_IF((bool)_D));

        if (!res._DU)
            res._DU.reset(new NumModel(model()));
        if (!_D)
        {
            *res._DU = res.V();
            model()->mul(*res._DU, _UV_small[1].V, *res._DU);
            model()->untransform(Vn1.V(), Vn1.V());
            model()->sub(Vn1.V(), *res._DU, *res._DU, ModelFlags::NORMALIZE_FORCE);
        }
        else
        {
            model()->state()->set_const_mulby(-1);
            model()->mulsub(res.V(), *_P, Vn1.V(), *res._DU, ModelFlags::ARG2_TRANSFORM | ModelFlags::CONST_MULBY | ModelFlags::START_NEXT_TRANSFORM);
        }

        if (!_invD)
        {
            Giant tmp;
            if (!_D)
                tmp = _UV_small[1].DU;
            else
                tmp = *_D;
            tmp.inv(model()->N());
            _invD.reset(new NumModel(model()));
            *_invD = tmp;
        }
        model()->mul(*res._DU, *_invD, res.U(), ModelFlags::ARG2_TRANSFORM);

        res._parity = Vn.parity();
    }

    void LucasUVArithmetic::add(LucasUV& a, LucasUV& b, LucasUV& res)
    {
        add(a, b, res, ModelFlags::START_NEXT_TRANSFORM);
    }

    void LucasUVArithmetic::sub(LucasUV& a, LucasUV& b, LucasUV& res)
    {
        add(a, b, res, ModelFlags::START_NEXT_TRANSFORM | LUCASADD_NEGATIVE);
    }

    void LucasUVArithmetic::neg(LucasUV& a, LucasUV& res)
    {
        if (&res != &a)
            copy(a, res);
        if (negativeQ() && a.parity())
            model()->neg(res.V(), res.V());
        else
        {
            model()->neg(res.U(), res.U());
            if (res._DU)
                model()->neg(*res._DU, *res._DU);
        }
    }

    void LucasUVArithmetic::dbl(LucasUV& a, LucasUV& res)
    {
        dbl(a, res, ModelFlags::START_NEXT_TRANSFORM);
    }

    void LucasUVArithmetic::add(LucasUV& a, LucasUV& b, LucasUV& res, int options)
    {
        NumModel* aU = a._U.get();
        if (aU == res._U.get())
        {
            if (!_tmp)
                _tmp.reset(new NumModel(model()));
            std::swap(_tmp, res._U);
        }
        optimize(b);
        int optionsU = (options & LUCASADD_OPTIMIZE) ? (!_D ? (options & ~ModelFlags::START_NEXT_TRANSFORM) : (options | ModelFlags::START_NEXT_TRANSFORM)) : options;

        if ((options & LUCASADD_NEGATIVE) && negativeQ() && b.parity())
            model()->mulmulsub(a.V(), b.U(), *aU, b.V(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | ModelFlags::ARG4_TRANSFORM | optionsU);
        else if (options & LUCASADD_NEGATIVE)
            model()->mulmulsub(*aU, b.V(), a.V(), b.U(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | ModelFlags::ARG4_TRANSFORM | optionsU);
        else
            model()->mulmuladd(*aU, b.V(), a.V(), b.U(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | ModelFlags::ARG4_TRANSFORM | optionsU);

        if ((options & LUCASADD_OPTIMIZE) && b._DU.get() != res._DU.get())
            force_optimize(res);

        if ((options & LUCASADD_NEGATIVE) && negativeQ() && b.parity())
            model()->mulmulsub(*aU, *b._DU, a.V(), b.V(), res.V(), options);
        else if (options & LUCASADD_NEGATIVE)
            model()->mulmulsub(a.V(), b.V(), *aU, *b._DU, res.V(), options);
        else
            model()->mulmuladd(a.V(), b.V(), *aU, *b._DU, res.V(), options);

        if ((options & LUCASADD_OPTIMIZE) && b._DU.get() == res._DU.get())
            force_optimize(res);

        if (!(options & LUCASADD_OPTIMIZE))
            res._DU.reset();
        res._parity = (a.parity() != b.parity());
    }

    void LucasUVArithmetic::dbl(LucasUV& a, LucasUV& res, int options)
    {
        int optionsU = (options & LUCASADD_OPTIMIZE) ? (!_D ? (options & ~ModelFlags::START_NEXT_TRANSFORM) : (options | ModelFlags::START_NEXT_TRANSFORM)) : options;
        model()->state()->set_const_mulby(2);
        model()->mul(a.V(), a.U(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::CONST_MULBY | optionsU);
        if (options & LUCASADD_OPTIMIZE)
            force_optimize(res);
        else
            res._DU.reset();

        model()->state()->set_const_postaddin(negativeQ() && a.parity() ? 1 : -1);
        model()->mul(a.V(), a.V(), res.V(), ModelFlags::CONST_MULBY | ModelFlags::CONST_ADDIN | options);
        //model()->mul(a.V(), a.V(), res.V(), ModelFlags::CONST_MULBY);
        //gwsmalladd(model()->gwdata(), negativeQ() && a.parity() ? 1 : -1, *res.V());
        /*if (!_half_fma)
        {
            if (!_half)
            {
                _half.reset(new NumModel(model()));
                *_half = ((model()->N() + 1) >> 1);
            }
            _half_fma.reset(new NumModel(model()));
            gwfft_for_fma(model()->gwdata(), **_half, **_half_fma);
        }
        model()->mulsub(a.V(), a.V(), *_half_fma, res.V(), ModelFlags::CONST_MULBY | options);*/
     
        res._parity = false;
    }

    void LucasUVArithmetic::dbl_add_small(LucasUV& a, int index, LucasUV& res, int options)
    {
        if (!_D && abs(index) >= _UV_small.size())
            throw ArithmeticException();
        if (_D && abs(index) > 1)
            throw ArithmeticException();

        if (index == 0)
        {
            dbl(a, res, options);
            return;
        }

        model()->mul(a.V(), a.U(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM);
        if (!_half_fma)
        {
            if (!_half)
            {
                _half.reset(new NumModel(model()));
                *_half = ((model()->N() + 1) >> 1);
            }
            _half_fma.reset(new NumModel(model()));
            model()->transform_for_fma(*_half, *_half_fma);
        }
        if (negativeQ() && a.parity())
            model()->muladd(a.V(), a.V(), model()->is_careful() ? *_half : *_half_fma, res.V(), 0);
        else
            model()->mulsub(a.V(), a.V(), model()->is_careful() ? *_half : *_half_fma, res.V(), 0);

        if (!_D)
        {
            if (!_tmp)
                _tmp.reset(new NumModel(model()));
            *_tmp = res.U();
            if (!_tmp2)
                _tmp2.reset(new NumModel(model()));
            *_tmp2 = res.V();
            model()->mul(res.U(), _UV_small[abs(index)].V, res.U());
            model()->mul(*_tmp2, _UV_small[abs(index)].U, *_tmp2);
            model()->mul(res.V(), _UV_small[abs(index)].V, res.V());
            model()->mul(*_tmp, _UV_small[abs(index)].DU, *_tmp);

            if (index < 0 && negativeQ() && (index & 1))
                model()->sub(*_tmp2, res.U(), res.U(), ModelFlags::NORMALIZE_FORCE);
            else if (index < 0)
                model()->sub(res.U(), *_tmp2, res.U(), ModelFlags::NORMALIZE_FORCE);
            else
                model()->add(res.U(), *_tmp2, res.U(), ModelFlags::NORMALIZE_FORCE);

            if (options & LUCASADD_OPTIMIZE)
            {
                std::swap(_tmp2, res._DU);
                force_optimize(res);
            }
            else
                res._DU.reset();

            if (index < 0 && negativeQ() && (index & 1))
                model()->sub(*_tmp, res.V(), res.V(), ModelFlags::NORMALIZE_FORCE);
            else if (index < 0)
                model()->sub(res.V(), *_tmp, res.V(), ModelFlags::NORMALIZE_FORCE);
            else
                model()->add(res.V(), *_tmp, res.V(), ModelFlags::NORMALIZE_FORCE);
        }
        else
        {
            int optionsU = (options & LUCASADD_OPTIMIZE) ? (options | ModelFlags::START_NEXT_TRANSFORM) : options;
            if (!_tmp)
                _tmp.reset(new NumModel(model()));
            std::swap(_tmp, res._U);

            if (index < 0 && negativeQ() && (index & 1))
            {
                model()->state()->set_const_mulby(-1);
                model()->mulsub(*_tmp, *_P, res.V(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | ModelFlags::CONST_MULBY | optionsU);
            }
            else if (index < 0)
                model()->mulsub(*_tmp, *_P, res.V(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | optionsU);
            else
                model()->muladd(*_tmp, *_P, res.V(), res.U(), ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::ARG3_TRANSFORM | optionsU);

            if (options & LUCASADD_OPTIMIZE)
                force_optimize(res);
            else
                res._DU.reset();

            if (index < 0 && negativeQ() && (index & 1))
                model()->mulmulsub(*_tmp, *_D, res.V(), *_P, res.V(), options);
            else if (index < 0)
                model()->mulmulsub(res.V(), *_P, *_tmp, *_D, res.V(), options);
            else
                model()->mulmuladd(res.V(), *_P, *_tmp, *_D, res.V(), options);
        }

        res._parity = (index & 1);
    }

    void LucasUVArithmetic::optimize(LucasUV& a)
    {
        if (!a._DU)
            force_optimize(a);
    }

    void LucasUVArithmetic::force_optimize(LucasUV& a)
    {
        if (!a._DU)
            a._DU.reset(new NumModel(model()));
        if (!_D)
        {
            model()->untransform(a.U(), *a._DU);
            model()->mul(*a._DU, _UV_small[1].DU, *a._DU);
        }
        else
            model()->mul(*_D, a.U(), *a._DU, ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM);
    }

    void LucasUVArithmetic::mul(LucasUV& a, Giant& b, LucasUV& res)
    {
        int len = b.bitlen();
        int W;
        for (W = 2; W < 16 && /*3 + 3*(1 << (W - 1)) <= maxSize &&*/ (3 << (W - 2)) + len/0.69*(2 + 2/(W + 1.0)) > (3 << (W - 1)) + len/0.69*(2 + 2/(W + 2.0)); W++);
        std::vector<int16_t> naf_w;
        get_NAF_W(W, b, naf_w);
        mul(a, W, naf_w, res);
    }

    void LucasUVArithmetic::mul(LucasUV& a, int W, std::vector<int16_t>& naf_w, LucasUV& res)
    {
        int i, j;

        std::vector<std::unique_ptr<LucasUV>> u;
        for (i = 0; i < (1 << (W - 2)); i++)
            u.emplace_back(new LucasUV(*this));

        // Dictionary
        copy(a, *u[0]);
        optimize(*u[0]);
        if (W > 2)
        {
            dbl(a, res, ModelFlags::START_NEXT_TRANSFORM);
            for (i = 1; i < (1 << (W - 2)); i++)
                add(res, *u[i - 1], *u[i], LUCASADD_OPTIMIZE | ModelFlags::START_NEXT_TRANSFORM);
        }

        // Signed window
        copy(*u[naf_w.back()/2], res);
        for (i = (int)naf_w.size() - 2; i >= 0; i--)
        {
            if (naf_w[i] != 0)
            {
                for (j = 1; j < W; j++)
                    dbl(res, res, ModelFlags::START_NEXT_TRANSFORM);
                dbl(res, res, ModelFlags::START_NEXT_TRANSFORM);
                add(res, *u[abs(naf_w[i])/2], res, (i > 0 ? ModelFlags::START_NEXT_TRANSFORM : 0) | (naf_w[i] < 0 ? LUCASADD_NEGATIVE : 0));
            }
            else
                dbl(res, res, (i > 0 ? ModelFlags::START_NEXT_TRANSFORM : 0));
        }
        _tmp.reset();
    }
}
