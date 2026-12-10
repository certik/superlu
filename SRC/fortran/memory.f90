!> Translation of SRC/memory.c.
!>
!> Precision-independent memory-related routines:
!>   superlu_malloc, superlu_free, SetIWork, copy_mem_int, user_bcopy,
!>   int32Malloc, intMalloc, int32Calloc, intCalloc.

!> Production-mode wrapper around libc malloc.
type(c_ptr) function superlu_malloc(size) bind(C, name="superlu_malloc")
    use iso_c_binding, only: c_ptr, c_size_t
    use superlu_libc, only: libc_malloc
    implicit none
    integer(c_size_t), value :: size

    superlu_malloc = libc_malloc(size)
end function superlu_malloc

!> Production-mode wrapper around libc free.
subroutine superlu_free(addr) bind(C, name="superlu_free")
    use iso_c_binding, only: c_ptr
    use superlu_libc, only: libc_free
    implicit none
    type(c_ptr), value :: addr

    call libc_free(addr)
end subroutine superlu_free

!> Set up pointers for integer working arrays.
subroutine SetIWork(m, n, panel_size, iworkptr, segrep, parent, xplore, &
                    repfnz, panel_lsub, xprune, marker) bind(C, name="SetIWork")
    use iso_c_binding, only: c_int, c_ptr, c_loc
    use superlu_kinds, only: int_t
    use superlu_types, only: SLU_EMPTY
    use superlu_api, only: ifill, intMalloc
    implicit none
    integer(c_int), value :: m, n, panel_size
    integer(c_int), target :: iworkptr(0:*)
    type(c_ptr), intent(out) :: segrep, parent, xplore, repfnz, panel_lsub, &
                                xprune, marker
    integer(c_int) :: off_repfnz, off_panel_lsub, off_marker

    off_repfnz = 2 * m
    off_panel_lsub = off_repfnz + panel_size * m
    off_marker = off_panel_lsub + panel_size * m

    segrep = c_loc(iworkptr(0))
    parent = c_loc(iworkptr(m))
    repfnz = c_loc(iworkptr(off_repfnz))
    panel_lsub = c_loc(iworkptr(off_panel_lsub))
    marker = c_loc(iworkptr(off_marker))

    call ifill(iworkptr(off_repfnz), m * panel_size, SLU_EMPTY)
    call ifill(iworkptr(off_panel_lsub), m * panel_size, SLU_EMPTY)

    xplore = intMalloc(int(m, int_t))
    xprune = intMalloc(int(n, int_t))
end subroutine SetIWork

!> Deprecated: copy howmany int_t elements from old to new.
subroutine copy_mem_int(howmany, old, new) bind(C, name="copy_mem_int")
    use iso_c_binding, only: c_ptr, c_f_pointer
    use superlu_kinds, only: int_t
    implicit none
    integer(int_t), value :: howmany
    type(c_ptr), value :: old, new
    integer(int_t), pointer :: iold(:), inew(:)
    integer(int_t) :: i

    if (howmany <= 0) return
    call c_f_pointer(old, iold, [howmany])
    call c_f_pointer(new, inew, [howmany])
    do i = 1, howmany
        inew(i) = iold(i)
    end do
end subroutine copy_mem_int

!> Deprecated: copy bytes backwards from src to dest.
subroutine user_bcopy(src, dest, bytes) bind(C, name="user_bcopy")
    use iso_c_binding, only: c_char, c_int
    implicit none
    character(kind=c_char) :: src(0:*), dest(0:*)
    integer(c_int), value :: bytes
    integer(c_int) :: i

    do i = bytes - 1, 0, -1
        dest(i) = src(i)
    end do
end subroutine user_bcopy

!> Allocate n 32-bit integers via superlu_malloc.
type(c_ptr) function int32Malloc(n) bind(C, name="int32Malloc")
    use iso_c_binding, only: c_int, c_ptr, c_size_t, c_sizeof, c_associated, &
                             c_null_char
    use superlu_libc, only: NL
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(c_int), value :: n
    type(c_ptr) :: buf

    buf = superlu_malloc(int(n, c_size_t) * c_sizeof(0_c_int))
    if (.not. c_associated(buf)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for buf in int32Malloc()" // NL // c_null_char)
    end if
    int32Malloc = buf
end function int32Malloc

!> Allocate n int_t integers via superlu_malloc.
type(c_ptr) function intMalloc(n) bind(C, name="intMalloc")
    use iso_c_binding, only: c_ptr, c_size_t, c_sizeof, c_associated, &
                             c_null_char
    use superlu_kinds, only: int_t
    use superlu_libc, only: NL
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(int_t), value :: n
    type(c_ptr) :: buf

    buf = superlu_malloc(int(n, c_size_t) * c_sizeof(0_int_t))
    if (.not. c_associated(buf)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for buf in intMalloc()" // NL // c_null_char)
    end if
    intMalloc = buf
end function intMalloc

!> Allocate and zero-initialize n 32-bit integers.
type(c_ptr) function int32Calloc(n) bind(C, name="int32Calloc")
    use iso_c_binding, only: c_int, c_ptr, c_size_t, c_sizeof, c_associated, &
                             c_f_pointer, c_null_char
    use superlu_libc, only: NL
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(c_int), value :: n
    type(c_ptr) :: buf
    integer(c_int), pointer :: p(:)
    integer(c_int) :: i

    buf = superlu_malloc(int(n, c_size_t) * c_sizeof(0_c_int))
    if (.not. c_associated(buf)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for buf in intCalloc()" // NL // c_null_char)
    end if
    if (n > 0) then
        call c_f_pointer(buf, p, [n])
        do i = 1, n
            p(i) = 0
        end do
    end if
    int32Calloc = buf
end function int32Calloc

!> Allocate and zero-initialize n int_t integers.
type(c_ptr) function intCalloc(n) bind(C, name="intCalloc")
    use iso_c_binding, only: c_ptr, c_size_t, c_sizeof, c_associated, &
                             c_f_pointer, c_null_char
    use superlu_kinds, only: int_t
    use superlu_libc, only: NL
    use superlu_api, only: superlu_malloc, superlu_abort_and_exit
    implicit none
    integer(int_t), value :: n
    type(c_ptr) :: buf
    integer(int_t), pointer :: p(:)
    integer(int_t) :: i

    buf = superlu_malloc(int(n, c_size_t) * c_sizeof(0_int_t))
    if (.not. c_associated(buf)) then
        call superlu_abort_and_exit( &
            "SUPERLU_MALLOC fails for buf in intCalloc()" // NL // c_null_char)
    end if
    if (n > 0) then
        call c_f_pointer(buf, p, [n])
        do i = 1, n
            p(i) = 0
        end do
    end if
    intCalloc = buf
end function intCalloc
