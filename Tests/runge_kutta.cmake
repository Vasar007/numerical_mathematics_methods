file(WRITE input.txt "\n\n")
file(REMOVE rkm_auto_addressing.txt)
execute_process(COMMAND "${PROGRAM}" INPUT_FILE input.txt
    OUTPUT_FILE runge_kutta.log RESULT_VARIABLE result)
if (NOT result STREQUAL "0")
    message(FATAL_ERROR "Runge-Kutta calculation failed: ${result}")
endif()

file(STRINGS rkm_auto_addressing.txt samples REGEX "^[4-8] [0-9]+[.][0-9]+$")
list(LENGTH samples count)
if (NOT count EQUAL 10)
    message(FATAL_ERROR "Expected five samples from each Runge-Kutta method, got ${count}")
endif()
