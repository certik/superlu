! module superlu_libc: interfaces to the pieces of the C library that the
! Fortran implementation needs, plus small helpers for strings and for
! printing through C's stdout.
!
! All libc interfaces are prefixed with libc_ (libc_malloc, libc_free,
! libc_fgets, ...) so that they never clash with Fortran intrinsics or with
! SuperLU names.  C's stdin/stdout/stderr are available as the bind(C)
! variables libc_stdin, libc_stdout, libc_stderr (type(c_ptr), i.e. FILE *).
!
! Printing: all diagnostic output of the library goes through
!     call slu_print("text" // NL)
! which writes the string with fputs() to C's stdout.  This keeps the output
! in the same stdio buffer as the printf() output of the C parts and of the
! C test drivers, so the interleaving is identical to the C library no matter
! how stdout is buffered.  Use the fmt_* functions of module superlu_fmt to
! format numbers exactly like printf.
module superlu_libc
    use iso_c_binding, only: c_int, c_long, c_size_t, c_ptr, c_char, &
                             c_null_char, c_null_ptr, c_associated, &
                             c_f_pointer, c_double
    implicit none
    private

    !> struct timeval (Linux: time_t and suseconds_t are long)
    type, bind(C), public :: libc_timeval
        integer(c_long) :: tv_sec
        integer(c_long) :: tv_usec
    end type libc_timeval

    !> FILE *stdin, *stdout, *stderr
    type(c_ptr), bind(C, name="stdin"), public :: libc_stdin
    type(c_ptr), bind(C, name="stdout"), public :: libc_stdout
    type(c_ptr), bind(C, name="stderr"), public :: libc_stderr

    !> Newline, for building output lines: call slu_print("x" // NL)
    character(len=1), parameter, public :: NL = achar(10)

    integer(c_int), parameter, public :: LIBC_EOF = -1

    interface
        ! void *malloc(size_t size)
        type(c_ptr) function libc_malloc(size) bind(C, name="malloc")
            import :: c_ptr, c_size_t
            integer(c_size_t), value :: size
        end function libc_malloc

        ! void *calloc(size_t nmemb, size_t size)
        type(c_ptr) function libc_calloc(nmemb, size) bind(C, name="calloc")
            import :: c_ptr, c_size_t
            integer(c_size_t), value :: nmemb, size
        end function libc_calloc

        ! void *realloc(void *ptr, size_t size)
        type(c_ptr) function libc_realloc(ptr, size) bind(C, name="realloc")
            import :: c_ptr, c_size_t
            type(c_ptr), value :: ptr
            integer(c_size_t), value :: size
        end function libc_realloc

        ! void free(void *ptr)
        subroutine libc_free(ptr) bind(C, name="free")
            import :: c_ptr
            type(c_ptr), value :: ptr
        end subroutine libc_free

        ! void *memset(void *s, int c, size_t n)
        type(c_ptr) function libc_memset(s, c, n) bind(C, name="memset")
            import :: c_ptr, c_int, c_size_t
            type(c_ptr), value :: s
            integer(c_int), value :: c
            integer(c_size_t), value :: n
        end function libc_memset

        ! void *memcpy(void *dest, const void *src, size_t n)
        type(c_ptr) function libc_memcpy(dest, src, n) bind(C, name="memcpy")
            import :: c_ptr, c_size_t
            type(c_ptr), value :: dest, src
            integer(c_size_t), value :: n
        end function libc_memcpy

        ! void *memmove(void *dest, const void *src, size_t n)
        type(c_ptr) function libc_memmove(dest, src, n) bind(C, name="memmove")
            import :: c_ptr, c_size_t
            type(c_ptr), value :: dest, src
            integer(c_size_t), value :: n
        end function libc_memmove

        ! void exit(int status)
        subroutine libc_exit(status) bind(C, name="exit")
            import :: c_int
            integer(c_int), value :: status
        end subroutine libc_exit

        ! FILE *fopen(const char *path, const char *mode)
        type(c_ptr) function libc_fopen(path, mode) bind(C, name="fopen")
            import :: c_ptr, c_char
            character(kind=c_char) :: path(*), mode(*)
        end function libc_fopen

        ! int fclose(FILE *fp)
        integer(c_int) function libc_fclose(fp) bind(C, name="fclose")
            import :: c_int, c_ptr
            type(c_ptr), value :: fp
        end function libc_fclose

        ! int fflush(FILE *fp)
        integer(c_int) function libc_fflush(fp) bind(C, name="fflush")
            import :: c_int, c_ptr
            type(c_ptr), value :: fp
        end function libc_fflush

        ! char *fgets(char *s, int size, FILE *fp)
        type(c_ptr) function libc_fgets(s, size, fp) bind(C, name="fgets")
            import :: c_ptr, c_char, c_int
            character(kind=c_char) :: s(*)
            integer(c_int), value :: size
            type(c_ptr), value :: fp
        end function libc_fgets

        ! int fgetc(FILE *fp)
        integer(c_int) function libc_fgetc(fp) bind(C, name="fgetc")
            import :: c_int, c_ptr
            type(c_ptr), value :: fp
        end function libc_fgetc

        ! int ungetc(int c, FILE *fp)
        integer(c_int) function libc_ungetc(c, fp) bind(C, name="ungetc")
            import :: c_int, c_ptr
            integer(c_int), value :: c
            type(c_ptr), value :: fp
        end function libc_ungetc

        ! int fputs(const char *s, FILE *fp)
        integer(c_int) function libc_fputs(s, fp) bind(C, name="fputs")
            import :: c_int, c_ptr, c_char
            character(kind=c_char) :: s(*)
            type(c_ptr), value :: fp
        end function libc_fputs

        ! size_t strlen(const char *s)
        integer(c_size_t) function libc_strlen(s) bind(C, name="strlen")
            import :: c_size_t, c_ptr
            type(c_ptr), value :: s
        end function libc_strlen

        ! double strtod(const char *s, char **endptr)
        real(c_double) function libc_strtod(s, endptr) bind(C, name="strtod")
            import :: c_double, c_char, c_ptr
            character(kind=c_char) :: s(*)
            type(c_ptr) :: endptr
        end function libc_strtod

        ! long strtol(const char *s, char **endptr, int base)
        integer(c_long) function libc_strtol(s, endptr, base) bind(C, name="strtol")
            import :: c_long, c_char, c_ptr, c_int
            character(kind=c_char) :: s(*)
            type(c_ptr) :: endptr
            integer(c_int), value :: base
        end function libc_strtol

        ! int gettimeofday(struct timeval *tv, struct timezone *tz)
        integer(c_int) function libc_gettimeofday(tv, tz) bind(C, name="gettimeofday")
            import :: c_int, c_ptr, libc_timeval
            type(libc_timeval) :: tv
            type(c_ptr), value :: tz
        end function libc_gettimeofday
    end interface

    public :: libc_malloc, libc_calloc, libc_realloc, libc_free, libc_memset, &
              libc_memcpy, libc_memmove, libc_exit, libc_fopen, libc_fclose, &
              libc_fflush, libc_fgets, libc_fgetc, libc_ungetc, libc_fputs, &
              libc_strlen, libc_strtod, libc_strtol, libc_gettimeofday
    public :: slu_print, c_string, f_string, f_string_ptr

contains

    !> Write s (exactly, no newline added) to C's stdout with fputs.
    subroutine slu_print(s)
        character(len=*), intent(in) :: s
        integer(c_int) :: ierr
        ierr = libc_fputs(s // c_null_char, libc_stdout)
    end subroutine slu_print

    !> Fortran string -> NUL-terminated C string (character(kind=c_char)).
    function c_string(s) result(cs)
        character(len=*), intent(in) :: s
        character(kind=c_char, len=len(s)+1) :: cs
        cs = s // c_null_char
    end function c_string

    !> NUL-terminated C char array (dummy s(*)) -> Fortran string.
    function f_string(s) result(fs)
        character(kind=c_char), intent(in) :: s(*)
        character(len=:), allocatable :: fs
        integer :: n, i
        n = 0
        do while (s(n+1) /= c_null_char)
            n = n + 1
        end do
        allocate(character(len=n) :: fs)
        do i = 1, n
            fs(i:i) = s(i)
        end do
    end function f_string

    !> char * (as type(c_ptr)) -> Fortran string; "" for NULL.
    function f_string_ptr(p) result(fs)
        type(c_ptr), intent(in) :: p
        character(len=:), allocatable :: fs
        character(kind=c_char), pointer :: s(:)
        integer :: n, i
        if (.not. c_associated(p)) then
            fs = ""
            return
        end if
        n = int(libc_strlen(p))
        call c_f_pointer(p, s, [n])
        allocate(character(len=n) :: fs)
        do i = 1, n
            fs(i:i) = s(i)
        end do
    end function f_string_ptr

end module superlu_libc
