idf_component_register(
    SRCS "app_main.c"
         "../../src/novsa_dsp.c"
         "../../src/novsa_sync.c"
         "../../src/norff_lte.c"
         "../../src/norff_wifi.c"
    INCLUDE_DIRS "../../include"
    REQUIRES esp_app_format esp_sdr sdr_os esp_timer esp_hw_support esp_psram nvs_flash log
)
target_compile_definitions(${COMPONENT_LIB} PUBLIC NOVSA_RX_ONLY=1 NORFF_RX_ONLY=1)
target_compile_options(${COMPONENT_LIB} PRIVATE -O2 -Wall -Wextra -Werror)
