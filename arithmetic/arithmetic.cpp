
#include "arithmetic.h"

namespace arithmetic
{
    std::vector<std::unique_ptr<Arithmetic>>* _arithmetics = nullptr;
    std::vector<std::unique_ptr<Arithmetic>>& Arithmetic::arithmetics()
    {
        if (_arithmetics == nullptr)
            _arithmetics = new std::vector<std::unique_ptr<Arithmetic>>();
        return *_arithmetics;
    }

    Arithmetic* Arithmetic::get(const std::string& name)
    {
        for (auto it = Arithmetic::arithmetics().begin(); it != Arithmetic::arithmetics().end(); it++)
            if ((*it)->name() == name)
                return it->get();
        return nullptr;
    }

    void Arithmetic::print_arithmetics()
    {
        bool title = false;
        for (auto it = arithmetics().begin(); it != arithmetics().end(); it++)
        {
            ArithmeticCPU* arithmeticCPU = dynamic_cast<ArithmeticCPU*>(it->get());
            if (arithmeticCPU != nullptr)
            {
                if (!title)
                    printf("Available CPU arithmetics:\n");
                title = true;
                printf("\t%s\t%s by %s\n", (*it)->name().data(), (*it)->version().data(), (*it)->author().data());
            }
        }
        title = false;
        for (auto it = arithmetics().begin(); it != arithmetics().end(); it++)
        {
            ArithmeticGPU* arithmeticGPU = dynamic_cast<ArithmeticGPU*>(it->get());
            if (arithmeticGPU != nullptr)
            {
                if (!title)
                    printf("Available GPU arithmetics:\n");
                title = true;
                printf("\t%s\t%s by %s\n", (*it)->name().data(), (*it)->version().data(), (*it)->author().data());
            }
        }
        title = false;
        for (auto it = arithmetics().begin(); it != arithmetics().end(); it++)
        {
            ArithmeticCPU* arithmeticCPU = dynamic_cast<ArithmeticCPU*>(it->get());
            ArithmeticGPU* arithmeticGPU = dynamic_cast<ArithmeticGPU*>(it->get());
            if (arithmeticCPU == nullptr && arithmeticGPU == nullptr)
            {
                if (!title)
                    printf("Available other arithmetics:\n");
                title = true;
                printf("\t%s\t%s by %s\n", (*it)->name().data(), (*it)->version().data(), (*it)->author().data());
            }
        }
    }


    // Composite part

    void ModelArithmetic::addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options)
    {
        if (&a != &res1 && &b != &res1)
        {
            add(a, b, res1);
            sub(a, b, res2);
        }
        else if (&a != &res2 && &b != &res2)
        {
            sub(a, b, res2);
            add(a, b, res1);
        }
        else
        {
            NumModel tmp(this);
            add(a, b, tmp);
            sub(a, b, res2);
            res1 = tmp;
        }
    }

    void ModelArithmetic::addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (&c == &res)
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

    void ModelArithmetic::submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (&c == &res)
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

    void ModelArithmetic::muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (&c == &res || (options & ModelFlags::CONST_MULBY))
        {
            NumModel tmp = c;
            if (options & ModelFlags::CONST_MULBY)
                mul(tmp, _state->const_mulby(), tmp);
            mul(a, b, res, options);
            add(res, tmp, res);
        }
        else
        {
            mul(a, b, res, options);
            add(res, c, res);
        }
    }

    void ModelArithmetic::mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        if (&c == &res || (options & ModelFlags::CONST_MULBY))
        {
            NumModel tmp = c;
            if (options & ModelFlags::CONST_MULBY)
                mul(tmp, _state->const_mulby(), tmp);
            mul(a, b, res, options);
            sub(res, tmp, res);
        }
        else
        {
            mul(a, b, res, options);
            sub(res, c, res);
        }
    }

    void ModelArithmetic::mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        NumModel tmp(this);
        mul(c, d, tmp, options & (~ModelFlags::CONST_ADDIN));
        mul(a, b, res, options);
        add(res, tmp, res);
    }

    void ModelArithmetic::mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        NumModel tmp(this);
        mul(c, d, tmp, options & (~ModelFlags::CONST_ADDIN));
        mul(a, b, res, options);
        sub(res, tmp, res);
    }

    // Optional part

    void ModelArithmetic::div(NumModel& a, NumModel& b, NumModel& res)
    {
        Giant gb;
        NumModel inv_b(a.arithmetic());
        inv_b = (gb = b).inv(N());
        mul(a, inv_b, res);
    }

    void ModelArithmetic::div(NumModel& a, int32_t b, NumModel& res)
    {
        Giant gb;
        NumModel inv_b(a.arithmetic());
        inv_b = (gb = b).inv(N());
        mul(a, inv_b, res);
    }

    void ModelArithmetic::gcd(NumModel& a, NumModel& b, NumModel& res)
    {
        Giant ga, gb;
        res = (ga = a).gcd(gb = b);
    }

    void ModelArithmetic::inv(NumModel& a, NumModel& n, NumModel& res)
    {
        Giant ga, gn;
        res = (ga = a).inv(gn = n);
    }

    void ModelArithmetic::inv(NumModel& a, NumModel& res)
    {
        Giant ga;
        res = (ga = a).inv(N());
    }

    void ModelArithmetic::mod(NumModel& a, NumModel& b, NumModel& res)
    {
        Giant ga, gb;
        res = ((ga = a) %= (gb = b));
    }


    ReliableModelArithmetic* ModelState::create_reliable_arithmetic()
    {
        return new ReliableModelArithmetic(this);
    }

    void ReliableModelArithmetic::reset()
    {
        _op = 0;
        _suspect_ops.clear();
        _restart_flag = false;
        _failure_flag = false;
    }

    void ReliableModelArithmetic::restart(int op)
    {
        _op = op;
        _restart_flag = false;
    }

    void ReliableModelArithmetic::mul(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            // Try a normal operation.
            _state->set_error_check(true);
            _model->mul(a, b, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                // If roundoff exceeds maximum, mark the operation as suspect.
                _suspect_ops.insert(_op);
                // If either source is the same as destination, we can't redo the operation.
                // Need to restart from a checkpoint.
                if (payload(res) == payload(a) || payload(res) == payload(b))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            // If operation is marked as suspect, make a copy of the source arguments.
            NumModel s1 = a;
            NumModel s2 = b;
            // Retry it with original arguments in case it's a hardware problem.
            _state->set_error_check(true);
            _model->mul(a, b, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                // Not a hardware problem, retry carefully.
                _state->set_error_check(true);
                _model->carefully()->mul(s1, (payload(a) == payload(b)) ? s1 : s2, res);
                _state->set_error_check(false);
                // All is lost, need larger FFT.
                _failure_flag = _state->had_suspect_ops();
            }
            else // It's a hardware problem after all.
                _suspect_ops.erase(_op);
        }
        // Increase operation counter.
        _op++;
    }

    void ReliableModelArithmetic::addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->addmul(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            _state->set_error_check(true);
            _model->addmul(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->add(s1, s2, s1);
                _model->carefully()->mul(s1, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    void ReliableModelArithmetic::submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->submul(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            _state->set_error_check(true);
            _model->submul(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->sub(s1, s2, s1);
                _model->carefully()->mul(s1, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    void ReliableModelArithmetic::muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->muladd(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            _state->set_error_check(true);
            _model->muladd(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->mul(s1, (payload(a) == payload(b)) ? s1 : s2, res);
                if (options & ModelFlags::CONST_MULBY)
                    _model->carefully()->mul(s3, _state->const_mulby(), s3);
                _model->carefully()->add(res, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    void ReliableModelArithmetic::mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->mulsub(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            _state->set_error_check(true);
            _model->mulsub(a, b, c, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->mul(s1, (payload(a) == payload(b)) ? s1 : s2, res);
                if (options & ModelFlags::CONST_MULBY)
                    _model->carefully()->mul(s3, _state->const_mulby(), s3);
                _model->carefully()->sub(res, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    void ReliableModelArithmetic::mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->mulmuladd(a, b, c, d, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c) || payload(res) == payload(d))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            NumModel s4 = d;
            _state->set_error_check(true);
            _model->mulmuladd(a, b, c, d, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->mul(s1, (payload(a) == payload(b)) ? s1 : s2, res);
                _model->carefully()->mul(s3, (payload(c) == payload(d)) ? s3 : s4, s3);
                _model->carefully()->add(res, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    void ReliableModelArithmetic::mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            _state->set_error_check(true);
            _model->mulmulsub(a, b, c, d, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _suspect_ops.insert(_op);
                if (payload(res) == payload(a) || payload(res) == payload(b) || payload(res) == payload(c) || payload(res) == payload(d))
                    _restart_flag = true;
                else
                    suspect = true;
            }
        }
        if (suspect)
        {
            NumModel s1 = a;
            NumModel s2 = b;
            NumModel s3 = c;
            NumModel s4 = d;
            _state->set_error_check(true);
            _model->mulmulsub(a, b, c, d, res, options);
            _state->set_error_check(false);
            if (_state->had_suspect_ops())
            {
                _state->set_error_check(true);
                _model->carefully()->mul(s1, (payload(a) == payload(b)) ? s1 : s2, res);
                _model->carefully()->mul(s3, (payload(c) == payload(d)) ? s3 : s4, s3);
                _model->carefully()->sub(res, s3, res);
                _state->set_error_check(false);
                _failure_flag = _state->had_suspect_ops();
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }
}
