# Actividad 4 HPC - Paralelizacion MPI de la ecuacion de ondas

Alumno: **Jesus Garcia Nieto**

Repositorio preparado a partir del codigo base indicado en la actividad: `marc-85/1D_periodic_euler`. La version entregada paraleliza la ecuacion de ondas/adveccion lineal 1D con MPI mediante descomposicion de datos, dos *ghost elements* por proceso y comunicaciones punto a punto con `MPI_Sendrecv`.

## Contenido de la entrega

- `src/`: programa principal y unidades de compilacion.
- `includes/`: estructuras de datos, flujo, operador RHS y RK4.
- `scripts/`: ejecucion de strong scaling, weak scaling, graficas y sistema.
- `results/`: CSV de rendimiento usados en el informe.
- `figures/`: graficas de strong/weak scaling y eficiencias.
- `report/`: fuente LaTeX editable del informe.
- `informe_actividad4_hpc_jesus_garcia_nieto.pdf`: informe final para entregar.

## Compilacion

```bash
make
```

El compilador usado por defecto es `mpic++`.

## Ejecucion basica

```bash
mpirun -np 4 ./wave_mpi --points 100000 --tf 1.0 --cfl 2.4
```

Tambien puede fijarse un numero concreto de pasos temporales, util para comparar rendimiento de forma controlada:

```bash
mpirun -np 4 ./wave_mpi --points 800000 --steps 600 --cfl 2.4
```

La salida final del programa es una linea CSV con procesos, puntos, pasos, `dt`, tiempo, error `L2` y error de masa.

## Reproducir metricas y graficas

```bash
make sysinfo
make strong
make weak
make plots
make report
```

Tambien puede ejecutarse todo el flujo con:

```bash
make benchmark
```

Los valores por defecto son moderados para que se puedan repetir en un portatil:

- Strong scaling: `POINTS=800000`, `STEPS=600`, procesos `1 2 4 8`.
- Weak scaling: `LOCAL_POINTS=100000`, `STEPS=600`, procesos `1 2 4 8`.

Pueden modificarse sin tocar el codigo:

```bash
POINTS=1200000 STEPS=800 PROCS="1 2 4 8" make strong
LOCAL_POINTS=150000 STEPS=800 PROCS="1 2 4 8" make weak
```

Si OpenMPI pide permiso para lanzar mas procesos que nucleos disponibles, puede usarse:

```bash
EXTRA_MPI_ARGS="--oversubscribe" make strong
EXTRA_MPI_ARGS="--oversubscribe" make weak
```

## Limpieza

```bash
make clean
```
