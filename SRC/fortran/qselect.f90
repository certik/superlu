!> Translation of SRC/qselect.c (dqselect and sqselect).
!>
!> ?qselect(n, A, k): quickselect.  Returns the k-th largest element of
!> A[0:n-1] (0-based k, clamped to [0, n-1]); A is reordered in place.
!> The C code advances the array pointer (A += p); here an offset `off`
!> into the 0-based dummy A(0:*) plays that role.

function dqselect(n, A, k) bind(C, name="dqselect") result(res)
    use iso_c_binding, only: c_int, c_double
    implicit none
    integer(c_int), value :: n, k
    real(c_double) :: A(0:*)
    real(c_double) :: res
    integer(c_int) :: i, j, p, off
    real(c_double) :: val

    k = max(k, 0)
    k = min(k, n - 1)
    off = 0
    do while (n > 1)
        i = 0
        j = n - 1
        p = j
        val = A(off + p)
        do while (i < j)
            ! for (; i < p && A[i] >= val; i++);
            do while (i < p)
                if (.not. (A(off + i) >= val)) exit
                i = i + 1
            end do
            if (A(off + i) < val) then
                A(off + p) = A(off + i)
                p = i
            end if
            ! for (; j > p && A[j] <= val; j--);
            do while (j > p)
                if (.not. (A(off + j) <= val)) exit
                j = j - 1
            end do
            if (A(off + j) > val) then
                A(off + p) = A(off + j)
                p = j
            end if
        end do
        A(off + p) = val
        if (p == k) then
            res = val
            return
        else if (p > k) then
            n = p
        else
            p = p + 1
            n = n - p
            off = off + p
            k = k - p
        end if
    end do

    res = A(off)
end function dqselect

function sqselect(n, A, k) bind(C, name="sqselect") result(res)
    use iso_c_binding, only: c_int, c_float
    implicit none
    integer(c_int), value :: n, k
    real(c_float) :: A(0:*)
    real(c_float) :: res
    integer(c_int) :: i, j, p, off
    real(c_float) :: val

    k = max(k, 0)
    k = min(k, n - 1)
    off = 0
    do while (n > 1)
        i = 0
        j = n - 1
        p = j
        val = A(off + p)
        do while (i < j)
            do while (i < p)
                if (.not. (A(off + i) >= val)) exit
                i = i + 1
            end do
            if (A(off + i) < val) then
                A(off + p) = A(off + i)
                p = i
            end if
            do while (j > p)
                if (.not. (A(off + j) <= val)) exit
                j = j - 1
            end do
            if (A(off + j) > val) then
                A(off + p) = A(off + j)
                p = j
            end if
        end do
        A(off + p) = val
        if (p == k) then
            res = val
            return
        else if (p > k) then
            n = p
        else
            p = p + 1
            n = n - p
            off = off + p
            k = k - p
        end if
    end do

    res = A(off)
end function sqselect
