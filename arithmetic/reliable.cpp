
#include "arithmetic.h"

namespace arithmetic
{
    template<class T>
    void ReliableModelArithmetic<T>::mul(NumModel& a, NumModel& b, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            // Try a normal operation.
            set_error_check(true);
            T::mul(a, b, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                // If roundoff exceeds maximum, mark the operation as suspect.
                _suspect_ops.insert(_op);
                // If either source is the same as destination, we can't redo the operation.
                // Need to restart from a checkpoint.
                if (&res == &a || &res == &b)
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
            set_error_check(true);
            T::mul(a, b, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                // Not a hardware problem, retry carefully.
                set_error_check(true);
                T::carefully()->mul(s1, (&a == &b) ? s1 : s2, res);
                set_error_check(false);
                // All is lost, need larger FFT.
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else // It's a hardware problem after all.
                _suspect_ops.erase(_op);
        }
        // Increase operation counter.
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::addmul(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c)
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
            set_error_check(true);
            T::addmul(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->add(s1, s2, s1);
                T::carefully()->mul(s1, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::submul(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c)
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
            set_error_check(true);
            T::submul(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->sub(s1, s2, s1);
                T::carefully()->mul(s1, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::muladd(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c)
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
            set_error_check(true);
            T::muladd(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->mul(s1, (&a == &b) ? s1 : s2, res);
                if (options & ModelFlags::CONST_MULBY)
                    T::carefully()->mul(s3, T::state().const_mulby(), s3);
                T::carefully()->add(res, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::mulsub(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c)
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
            set_error_check(true);
            T::mulsub(a, b, c, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->mul(s1, (&a == &b) ? s1 : s2, res);
                if (options & ModelFlags::CONST_MULBY)
                    T::carefully()->mul(s3, T::state().const_mulby(), s3);
                T::carefully()->sub(res, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::mulmuladd(a, b, c, d, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c || &res == &d)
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
            set_error_check(true);
            T::mulmuladd(a, b, c, d, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->mul(s1, (&a == &b) ? s1 : s2, res);
                T::carefully()->mul(s3, (&c == &d) ? s3 : s4, s3);
                T::carefully()->add(res, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }

    template<class T>
    void ReliableModelArithmetic<T>::mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options)
    {
        bool suspect = _suspect_ops.count(_op) != 0;
        if (!suspect)
        {
            set_error_check(true);
            T::mulmulsub(a, b, c, d, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                _suspect_ops.insert(_op);
                if (&res == &a || &res == &b || &res == &c || &res == &d)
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
            set_error_check(true);
            T::mulmulsub(a, b, c, d, res, options);
            set_error_check(false);
            if (had_suspect_ops())
            {
                clear_errors();
                set_error_check(true);
                T::carefully()->mul(s1, (&a == &b) ? s1 : s2, res);
                T::carefully()->mul(s3, (&c == &d) ? s3 : s4, s3);
                T::carefully()->sub(res, s3, res);
                set_error_check(false);
                if (had_suspect_ops())
                {
                    clear_errors();
                    _failure_flag = true;
                }
            }
            else
                _suspect_ops.erase(_op);
        }
        _op++;
    }
}
