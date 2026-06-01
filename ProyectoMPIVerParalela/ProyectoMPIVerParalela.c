#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include "mpi.h"

#define N 10

typedef struct { 
    int existe; //0 no existe conexión, 1 si existe conexión
    int destino; //Nodo destino
    int peso; //Peso base de la arista
    double trafico; // Nivel de tráfico entre 0 y 100
    float distancia; // Distancia física 
    char tipoCamino; // Tipo de camino
    char nombre[30]; // Nombre del camino
} ARISTA;

typedef struct {
    ARISTA *MatRel; // Matriz de aristas
    int nMax; // Máximo de vértices
    int cVer; // Cantidad actual de vértices
    char *nombre; // Nombre de los vértices
} GRAFO;

//Definición de prototipos de las funciones a utilizar
int iniGrafo(GRAFO *g, int nm);
void insVer(GRAFO *g, char nombre);
void agregarArista(GRAFO *g, int origen, int destino, int peso, double trafico, float distancia, char tipo, char nombreCamino[]);
int obtenerPenalizacion(char tipo);
void llenarGrafoAleatorio(GRAFO *g, int numVertices);
double calcularCosto(ARISTA a);
void verCostos(GRAFO *g);
void dijkstra(GRAFO *g, char origen, double *distOut);
int minDist(double *dist, int *visitado, int vertices);
MPI_Datatype crearTipoArista();

int main(int argc, char *argv[])
{
    int idProc, numProc;

    //Función para la inicialización del entorno MPI
    MPI_Init(&argc, &argv);

    //Función para obtener el id del proceso actual
    MPI_Comm_rank(MPI_COMM_WORLD, &idProc);

    //Función para obtener el número total de procesos
    MPI_Comm_size(MPI_COMM_WORLD, &numProc);

    //Función para definir un nuevo tipo de dato, en este caso el tipo ARISTA
    MPI_Datatype MPI_ARISTA = crearTipoArista();

    //Se crea e inicializa un nuevo grafo
    GRAFO g;
    iniGrafo(&g, N);

    //Si es el proceso 0 entonces llena todo el grafo de forma aleatoria e imprime el grafo
    if(idProc == 0)
    {
        srand(time(NULL));
        llenarGrafoAleatorio(&g, N);
        printf("\n=== Matriz de costos ===\n");
        verCostos(&g);
    }


    //MPI_Bcast para pasar la informacion de la cantidad de vertices, los nombres y la matriz de relación
    MPI_Bcast(&g.cVer,  1,    MPI_INT,  0, MPI_COMM_WORLD);
    MPI_Bcast(g.nombre, N,    MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(g.MatRel, N * N, MPI_ARISTA, 0, MPI_COMM_WORLD);

    //Arreglo donde el proceso 0 guardará todas las distancias
    double *todasDistancias = NULL;

    if(idProc == 0)
        todasDistancias = (double *)malloc(N * N * sizeof(double));

    //Cantidad base de nodos por proceso
    int base = g.cVer / numProc;
    //Nodos sobrantes         
    int residuo = g.cVer % numProc;

    //Cantidad de nodos que calculará este proceso
    int miCantidad = base + (idProc < residuo ? 1 : 0);
    //Índice inicial de nodos para este proceso
    int miInicio   = idProc * base + (idProc < residuo ? idProc : residuo);

    //Arreglo local para guardar resultados de este proceso
    double *misDist = (double *)malloc(miCantidad * N * sizeof(double));

    //For para que realice el algoritmo de dijkstra que le toca a este proceso
    for(int i = 0; i < miCantidad; i++)
    {
        //Obtiene el vertice origen correspondiente
        char origenChar = g.nombre[miInicio + i];
        //Ejecuta Dijkstra desde ese vértice
        dijkstra(&g, origenChar, misDist + i * N);
    }

    //Creacion de variables necesarias para el envio de cada proceso
    int *recvcounts = NULL;
    int *displs     = NULL;

    if(idProc == 0)
    {
        recvcounts = (int *)malloc(numProc * sizeof(int));
        displs     = (int *)malloc(numProc * sizeof(int));
    }

    //Variable para determinar la cantidad de datos que enviara cada proceso
    int miEnvio = miCantidad * N;
    //Recolección de cuantos datos enviara cada proceso
    MPI_Gather(&miEnvio, 1, MPI_INT, recvcounts, 1, MPI_INT, 0, MPI_COMM_WORLD);

    //Calculo de desplazamientos para Gatherv
    if(idProc == 0)
    {
        displs[0] = 0;
        for(int i = 1; i < numProc; i++)
            displs[i] = displs[i-1] + recvcounts[i-1];
    }

    //Recolección de los resultados
    MPI_Gatherv(misDist, miEnvio, MPI_DOUBLE, todasDistancias, recvcounts, displs, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    //Impresion de los resultados finales
    if(idProc == 0)
    {
        printf("\n=== Dijkstra paralelo - distancias minimas ===\n");
        for(int i = 0; i < g.cVer; i++)
        {
            printf("\nDesde %c:\n", g.nombre[i]);
            for(int j = 0; j < g.cVer; j++)
            {
                double d = todasDistancias[i * N + j];
                if(d >= INT_MAX)
                    printf("  %c -> INF\n", g.nombre[j]);
                else
                    printf("  %c -> %.2lf\n", g.nombre[j], d);
            }
        }

        //Liberacion de memoria
        free(todasDistancias);
        free(recvcounts);
        free(displs);
    }

    //Liberacion de memoria
    free(misDist);
    free(g.nombre);
    free(g.MatRel);
    MPI_Type_free(&MPI_ARISTA);
    MPI_Finalize();

    return 0;
}

//Función para la creación de un tipo para MPI para la estructura ARISTA
MPI_Datatype crearTipoArista()
{
    MPI_Datatype nuevoTipo;

    //Cuántos campos tiene la estructura ARISTA
    int count = 7;

    //Tamaño de bloques por campo
    int bloques[7] = {1, 1, 1, 1, 1, 1, 30};

    // Desplazamientos de memoria
    MPI_Aint desplaz[7];

    //Tipos MPI correspondientes
    MPI_Datatype tipos[7] = {MPI_INT, MPI_INT, MPI_INT, MPI_DOUBLE, MPI_FLOAT, MPI_CHAR, MPI_CHAR};

    //Variable auxiliar
    ARISTA dummy;
    MPI_Aint base_addr;

    //Obtiene dirección base
    MPI_Get_address(&dummy,           &base_addr);

    //Obtiene dirección de cada campo
    MPI_Get_address(&dummy.existe,    &desplaz[0]);
    MPI_Get_address(&dummy.destino,   &desplaz[1]);
    MPI_Get_address(&dummy.peso,      &desplaz[2]);
    MPI_Get_address(&dummy.trafico,   &desplaz[3]);
    MPI_Get_address(&dummy.distancia, &desplaz[4]);
    MPI_Get_address(&dummy.tipoCamino,&desplaz[5]);
    MPI_Get_address(&dummy.nombre,    &desplaz[6]);

    //Convierte direcciones absolutas a relativas
    for(int i = 0; i < count; i++)
        desplaz[i] -= base_addr;

    //Crea el tipo de estructura para MPI
    MPI_Type_create_struct(count, bloques, desplaz, tipos, &nuevoTipo);
    //Confirma el tipo
    MPI_Type_commit(&nuevoTipo);

    return nuevoTipo;
}

//Función para inicializar el grafo
int iniGrafo(GRAFO *g, int nm)
{
    int res = 0;

    //Apuntador para el nombre
    g->nombre = (char *)malloc(nm * sizeof(char));

    if(g->nombre)
    {
        //Apuntador para la matriz de relaciones del grafo
        g->MatRel = (ARISTA*)malloc(sizeof(ARISTA) * nm * nm);

        if(g->MatRel)
        {
            res = 1;

            //Se inicializa la matriz de relacion con que todos los vertices no tienen relacion
            for(int i = 0; i < (nm * nm); i++)
                g->MatRel[i].existe = 0;

            //Se asigna el numero maximo de vertices y la variable para la cantidad de vertices
            g->nMax = nm;
            g->cVer = 0;
        }
        else
            free(g->nombre); //Si no se pudo inicializar entonces se libera memoria
    }

    //Retorna un 1 si no hubo problema y un 0 si no se pudo inicializar
    return res;
}

//Función para insertar un vertice
void insVer(GRAFO *g, char nombre)
{
    //If para verificar que no se exceda el maximo de vertices del grafo
    if(g->cVer < g->nMax)
    {
        //Se inserta el nombre del vertice y se actializa la cantidad de vertices
        g->nombre[g->cVer] = nombre;
        g->cVer++;
    }
}


//Función para agregar una nueva arista
void agregarArista(GRAFO *g, int origen, int destino, int peso, double trafico, float distancia, char tipo, char nombreCamino[])
{
    //Posición en la que ira la nueva arista
    int pos = origen * g->nMax + destino;

    g->MatRel[pos].existe = 1;
    g->MatRel[pos].destino = destino;
    g->MatRel[pos].peso = peso;
    g->MatRel[pos].trafico = trafico;
    g->MatRel[pos].distancia = distancia;
    g->MatRel[pos].tipoCamino = tipo;

    strcpy(g->MatRel[pos].nombre, nombreCamino);
}

//Función para obtener la penalizacion de tipoCamino
int obtenerPenalizacion(char tipo)
{
    int penalizacion=-1;

    switch(tipo)
    {
        case 'A': penalizacion = 0;
                break;
        case 'U': penalizacion = 10;
                break;
        case 'T': penalizacion = 25;
                break;
        case 'M': penalizacion = 20;
                break;
        case 'C': penalizacion = 15;
                break;
        case 'F': penalizacion = 30;
                break;

        default: penalizacion = -1;
    }

    return penalizacion;
}

//Función para llenar un grafo aleatoriamente
void llenarGrafoAleatorio(GRAFO *g, int numVertices)
{
    char tipos[] = {'A', 'U', 'T', 'M', 'C', 'F'};

    //For para insertar vértices
    for(int i = 0; i < numVertices; i++)
    {
        insVer(g, 'A' + i);
    }

    for(int i = 0; i < numVertices; i++)
    {
        for(int j = 0; j < numVertices; j++)
        {
            if(i != j)
            {
                if(rand() % 2)
                {
                    int peso = rand() % 91 + 10;
                    double trafico = rand() % 101;
                    float distancia = (rand() % 500) / 10.0;

                    char tipo = tipos[rand() % 6];

                    char nombreCamino[30];

                    nombreCamino[0] = g->nombre[i];
                    nombreCamino[1] = '-';
                    nombreCamino[2] = g->nombre[j];
                    nombreCamino[3] = '\0'; 

                    agregarArista(g, i, j, peso, trafico, distancia, tipo, nombreCamino);
                }
            }
        }
    }
}

//Función para calcular el costro que genera una arista
double calcularCosto(ARISTA a)
{
    double res = 0;
    
    res = a.peso + (a.trafico * 0.5) + a.distancia + obtenerPenalizacion(a.tipoCamino);

    return res;
}

//Función para ver los costos del grafo
void verCostos(GRAFO *g)
{
    printf("\n      ");

    for(int i = 0; i < g->cVer; i++)
        printf("%8c", *(g->nombre + i));

    printf("\n");

    for(int i = 0; i < g->cVer; i++)
    {
        printf("%4c  ", *(g->nombre + i));

        for(int j = 0; j < g->cVer; j++)
        {
            ARISTA *a = (g->MatRel + (i * g->nMax) + j);

            if(a->existe)
                printf("%8.1lf", calcularCosto(*a));
            else
                printf("%8s", "-");
        }

        printf("\n");
    }
}

//Función de algotimo de dijkstra
void dijkstra(GRAFO *g, char origen, double *distOut)
{
    //Arreglo de distancias
    double *dist = (double *)malloc(g->cVer * sizeof(double));
    //Arreglo de nodos visitados
    int *visitado = (int *)malloc(g->cVer * sizeof(int));
    //Indice del nodo de origen y el nodo actual con menor distancia
    int ori = -1, u;

    //For para la inicialización del algoritmo para indicar que no se conoce ningun camino
    for(int i = 0; i < g->cVer; i++)
    {
        dist[i] = INT_MAX;
        visitado[i] = 0;
        if(g->nombre[i] == origen) 
            ori = i;
    }

    if(ori != -1)
    {
        dist[ori] = 0;
        for(int cont = 0; cont < g->cVer - 1; cont++)
        {
            u = minDist(dist, visitado, g->cVer);
            if(u == -1) 
                break;
            
            visitado[u] = 1;
            for(int v = 0; v < g->cVer; v++)
            {
                ARISTA *a = g->MatRel + u * g->nMax + v;
                if(!visitado[v] && a->existe && dist[u] != INT_MAX)
                {
                    double costo = calcularCosto(*a);
                    if(dist[u] + costo < dist[v])
                        dist[v] = dist[u] + costo;
                }
            }
        }
    }

    for(int i = 0; i < g->cVer; i++)
        distOut[i] = dist[i];

    free(dist);
    free(visitado);
}

//Función para obtener la distancia minima
int minDist(double *dist, int *visitado, int vertices)
{
    double min = INT_MAX;
    int pos = -1;

    for(int i = 0; i < vertices; i++)
    {
        if(!*(visitado + i) && *(dist + i) < min)
        {
            min = *(dist + i);
            pos = i;
        }
    }

    return pos;
}