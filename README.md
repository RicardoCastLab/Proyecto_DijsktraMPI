# Dijkstra Paralelo con MPI

Implementación paralela del algoritmo de Dijkstra utilizando MPI (Message Passing Interface) para el cálculo de caminos mínimos en grafos ponderados.

El proyecto explora conceptos de computación paralela y comunicación entre procesos mediante paso de mensajes, distribuyendo parte del trabajo entre múltiples procesos para acelerar la ejecución del algoritmo.

## Tecnologías utilizadas

* Lenguaje C
* MPI (Message Passing Interface)
* Programación Paralela
* Algoritmos de Grafos

## Funcionalidades

* Lectura de grafos ponderados.
* Cálculo de caminos mínimos desde un vértice origen.
* Distribución de trabajo entre múltiples procesos MPI.
* Comunicación entre procesos mediante paso de mensajes.
* Obtención de las distancias mínimas hacia todos los vértices.

## Conceptos implementados

* Algoritmo de Dijkstra.
* Computación paralela.
* Comunicación punto a punto.
* Operaciones colectivas de MPI.
* Sincronización de procesos.
* Distribución de datos entre procesos.

## Compilación

Para su correcta ejecución es necesario hacerlo desde una maquina con S.O. Linux y que tenga descargado las dependencias para ejecutar proyectos de MPI.

```bash
mpicc ProyectoMPIVerParalela.c -o dijkstra
```

## Ejecución

```bash
mpirun -np 4 ./dijkstra
```

Donde:

* `-np 4` indica que se ejecutarán 4 procesos MPI.

## Aprendizajes

Este proyecto permitió comprender los fundamentos de la programación paralela mediante MPI, incluyendo la distribución de tareas, la comunicación entre procesos y la adaptación de algoritmos secuenciales a entornos paralelos.

## Aplicaciones

Los algoritmos de caminos mínimos tienen aplicaciones en:

* Redes de comunicación.
* Sistemas de navegación.
* Optimización de rutas.
* Sistemas de transporte.
* Análisis de redes.
