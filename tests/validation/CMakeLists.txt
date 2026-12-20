# cm1k_validate compares the dynamics with Fortran dumps (see its header). The
# dumps are large and live on Perlmutter, so the ctest entries exist only when
# CM1K_REF_DIR points to them; the program itself is always built.
add_executable(cm1k_validate cm1k_validate.cpp)
target_link_libraries(cm1k_validate PRIVATE cm1k cm1k_testing)

if (CM1K_REF_DIR)
  set(p sp)
  if (CM1K_DOUBLE_PRECISION)
    set(p dp)
  endif()
  foreach(c bomex rico dyn dynz)
    if (EXISTS ${CM1K_REF_DIR}/${c}_${p}_n1)
      add_test(NAME validate_${c}_stages COMMAND cm1k_validate ${CM1K_REF_DIR}/${c}_${p}_n1 stages 1 10 100)
    endif()
  endforeach()
  foreach(c dyn dynz)
    if (EXISTS ${CM1K_REF_DIR}/${c}_${p}_n1)
      add_test(NAME validate_${c}_run COMMAND cm1k_validate ${CM1K_REF_DIR}/${c}_${p}_n1 run 1 10)
    endif()
  endforeach()
endif()
