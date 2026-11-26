# valarray in GCC 9.5.0 is incompatible with strict C++ compilers (icpx, clang)
# applying patch from 3rdparty/patches/libstdcxx
set(CHECK_SRC "${CMAKE_BINARY_DIR}/CMakeFiles/check_valarray.cpp")
if(NOT EXISTS "${CHECK_SRC}")
	file(WRITE "${CHECK_SRC}" "#include <valarray>\nint main(){return 0;}\n")
endif()

try_compile(CHECK_RES_OK
	${CMAKE_BINARY_DIR}/CMakeFiles/check_valarray
	"${CHECK_SRC}"
	CXX_STANDARD 17
	OUTPUT_VARIABLE CHECK_LOG
)

if(NOT CHECK_RES_OK)
	message(STATUS "libstdc++ <valarray> noexcept bug detected, patching")
	set(PATCH_DIR "${CMAKE_BINARY_DIR}/patched_libstdcxx")
	set(TARGET_HEADER "${PATCH_DIR}/bits/range_access.h")

	if(NOT EXISTS "${TARGET_HEADER}")
		file(DOWNLOAD
			"https://gcc.gnu.org/git/?p=gcc.git;a=blob_plain;f=libstdc%2B%2B-v3/include/bits/range_access.h;hb=2b2d97fc545635a0f6aa9c9ee3b017394bc494b"
			"${TARGET_HEADER}"
			TLS_VERIFY ON
		)
	endif()

	include_directories(BEFORE SYSTEM "${PATCH_DIR}")
endif()
