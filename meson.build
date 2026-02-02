project('libconfig', ['cpp', 'c'], version: 'v2.1.0', default_options: ['cpp_std=c++23'], meson_version: '>=1.5.0')

add_project_arguments('-fvisibility=default', language: 'cpp')

subdir('build-config')

executable('test_diffusion', 'main.cpp', dependencies: [mfem_dep, cli11_dep, config_dep, composition_dep])

