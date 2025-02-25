/*
    *******************************************************************************
    Copyright (c) 2017-2023 Team hiperlife
    Authors: Daniel Santos-Oliván, Alejandro Torres-Sánchez and Guillermo Vilanova
    Contributors:
    *******************************************************************************
    This file is part of hiperlife
    Project homepage: https://hiperlife.gitlab.io/hiperlife
    Distributed under the GNU General Public License, see the accompanying
    file LICENSE or https://opensource.org/license/gpl-3-0.
    *******************************************************************************
*/


#pragma once
#include "hl_DistributedData.h"
#include "hl_TypeDefs.h"

#include "hl_MeshCreator.h"
#include "hl_UnstructVtkMeshGenerator.h"

#include <vtkSmartPointer.h>
#include <vtkPointData.h>
#include <vtkUnstructuredGrid.h>

namespace hiperlife
{
    //FIXME: Document the class
    /*!
     * \class MeshLoaderFields
     * \brief Class to load meshes from files
     *
     */

    class MeshLoaderFields : public MeshCreator
    {
        public:

            /** @name Constructor / Destructor / Operator
             *   Copy constructors are deleted for memory safety but objects can be created from
             *   temporal objects through move constructors
             *  @{ */
            MeshLoaderFields(std::string tag = "MeshLoaderFields", MPI_Comm comm = MPI_COMM_WORLD) : MeshCreator(tag, comm){};
            MeshLoaderFields(MeshLoaderFields&& other) = default;
            MeshLoaderFields(const MeshLoaderFields& other) = delete;
            ~MeshLoaderFields() = default;
            MeshLoaderFields& operator=(const MeshLoaderFields& other) = delete;
            MeshLoaderFields& operator=(MeshLoaderFields&& other) = default;
            /** @} */ // end of constructors

            inline int getDataFieldIndex(const std::string& tag) const
            {
                auto it = std::find(loadedFieldsTags.begin(), loadedFieldsTags.end(), tag);
                return it != loadedFieldsTags.end() ? std::distance(loadedFieldsTags.begin(), it) : -1;
            }

            inline const std::vector<double>& getDataField(const std::string& tag) const
            {
                const int index = getDataFieldIndex(tag);
                if (index == -1)
                    throw std::runtime_error("Field " + tag + " not found in loaded fields.");
                return loadedFieldsData[index];
            }

            inline double getDataFieldNode(const std::string& tag, int i) const
            {
                const int index = getDataFieldIndex(tag);
                if (index == -1 or i >= loadedFieldsData[index].size())
                    throw std::runtime_error("Field " + tag + " not found in loaded fields or node index out of bounds.");
                return loadedFieldsData[index][i];
            }

        /** @name Object creation management
         *   Main function to set the name of the file
         *  @{*/
            /*! \brief Sets the name of the file to be loaded.*/ //FIXME: Is this function useful?
            void setFileName(std::string name){_name = name;};
            // /*! \brief Sets the processor that will load the mesh for sequential loaders.*/
            // void setMasterProcessor(int p){_mProc = p;};
            /** @} */ // end of object creation management


            /** @name Mesh loader functions
             *   Functions to load meshes
             *  @{*/
            /*! \brief Loads a mesh. The type of mesh is deduced by the extension of the file.
              \param name String with the path and name of the mesh
              \param meshType How the mesh will be readed, either in sequential or in parallel
             */
            void loadMesh(std::string name, MeshType meshType);
            /*! \brief Loads a mesh. The type of mesh is deduced by the extension of the file.
              \param name String with the path and name of the mesh
             */
            void loadVtk(std::string name, MeshType meshType){loadMesh(name, meshType);};
            /*! \brief Loads a Gmsh mesh
              \param name String with the path and name of the mesh
              \param meshType How the mesh will be readed, either in sequential or in parallel
             */
            void loadGmsh(std::string name, MeshType meshType){loadMesh(name, meshType);};

            void loadAllProcs(bool loadAllProcs){_loadAllProcs = loadAllProcs;};

            /** @} */ // end of object creation management

            //Auxiliary functions
            void printMesh(const std::string& mssg){_printMesh(mssg);};

        std::vector<std::string> loadedFieldsTags;
        std::vector<std::vector<double>> loadedFieldsData;
        vtkSmartPointer<vtkUnstructuredGrid> unstructuredGrid;

        public:
            //Main variables
            std::string _name{};
            DistributedData _disPts;
            DistributedData _disElem;
            int _mProc{};
            bool _loadAllProcs{false};

            // Interface functions
            void _saveMesh() override;
            void _reloadMesh() override;

            void _getPRefinedMesh(int orderInc) override;
            void _getPRefinedMesh(int orderIncX, int orderIncY, int orderIncZ) override;
            void _getHRefinedMesh(int refLevel) override;
            void _getHRefinedMesh_serial_triangles(int refLevel);
            void _getBoundaryMesh(std::vector<MAxis> vMAx) override;

            //Loaders
            void _serialVtkLoader();
            void _parallelLegacyVtkLoader();
            void _loadVtk();
            void _serialGmshLoader();
            void _parallelGmshLoader();
            void _loadGmsh();

            //Checks
            void _performSettingChecks();

            //Auxiliary functions
            void _printMesh(const std::string& mssg);
    };


    class CustomUnstructVtkMeshGenerator : public UnstructVtkMeshGenerator
    {
    public:
        void getHRefinedMesh(int refLevel)
        {
            _getHRefinedMesh(refLevel);
        }

    };

}
