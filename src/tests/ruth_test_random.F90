!< RUTH tests: the seed of the random inputs, fixed by default, printed, and overridable.
module ruth_test_random
!< RUTH tests: the seed of the random inputs, fixed by default, printed, and overridable.
!<
!< Every test program that draws random inputs calls `ruth_test_seed` before its first `random_number`. The seed is
!< RUTH_TEST_SEED_DEFAULT unless the environment variable `RUTH_TEST_SEED` gives another: an integer, or `random` for a
!< seed drawn from the clock. The program prints the seed it used, so any failure replays with
!< `RUTH_TEST_SEED=<seed> exe/<program>`. A fixed default makes every run of the suite draw the same states, and a test
!< that fails once fails every time; other seeds explore other states.
!<
!< The integer seed fills the generator's whole state through a linear congruential sequence modulo 2**31 (seeds equal
!< modulo 2**31 give the same stream); the arithmetic stays below 2**62, so no compiler's overflow check fires.
use penf, only : I8P
implicit none
private
public :: RUTH_TEST_SEED_DEFAULT, ruth_test_seed

integer(I8P), parameter :: RUTH_TEST_SEED_DEFAULT = 20261203_I8P !< The suite's seed when RUTH_TEST_SEED is not set.

contains
   subroutine ruth_test_seed(name)
   !< Seed the generator (RUTH_TEST_SEED or the default) and print the seed.
   character(*), intent(in) :: name           !< The program, for the printed line.
   character(64)            :: value          !< Value of RUTH_TEST_SEED.
   integer                  :: length, status !< Its length, the status of the query.
   integer                  :: ios            !< Status of the integer read.
   integer(I8P)             :: seed           !< The seed.
   integer(I8P)             :: count          !< Clock count, for `random`.
   integer(I8P)             :: s              !< State of the sequence that fills the generator's state.
   integer, allocatable     :: put(:)         !< The generator's state.
   integer                  :: n, i           !< Its size, a counter.

   seed = RUTH_TEST_SEED_DEFAULT
   call get_environment_variable('RUTH_TEST_SEED', value, length, status)
   if (status == 0 .and. length > 0) then
      if (trim(adjustl(value)) == 'random') then
         call system_clock(count)
         seed = mod(count, 1000000000_I8P)
      else
         read(value, *, iostat=ios) seed
         if (ios /= 0 .or. seed < 0_I8P) then
            print '(A,A,A)', name, ': RUTH_TEST_SEED must be a non-negative integer or "random", not ', trim(value)
            error stop 2
         endif
      endif
   endif
   call random_seed(size=n)
   allocate(put(n))
   s = mod(seed, 2_I8P**31)
   do i=1, n
      s = mod(s * 1103515245_I8P + 12345_I8P + int(i, I8P), 2_I8P**31) ! < 2**62 before the mod: no overflow
      put(i) = int(s - 2_I8P**30) ! a default integer, either sign
   enddo
   call random_seed(put=put)
   print '(A,A,A,I0,A)', '# ', name, ': seed ', seed, ' (RUTH_TEST_SEED=<integer> or random to change it)'
   endsubroutine ruth_test_seed
endmodule ruth_test_random
