#pragma once

#include <vector>
#include <string>

#include <hl_ParamStructure.h>
#include <hl_DOFsHandler.h>

/**
 * @brief Get all simulation files available
 *
 * @param simPrefix Prefix of the files to analyze
 * @param ext Extension of the simulation files
 * @param paramStr Parameters of the analysis, includes start, end, and interval among others
 * @return std::vector<std::string> Vector of simulation files
 */
std::vector<std::string> GetSimulationFiles(const std::string& simPrefix, const std::string& ext = "vtm",
                                            hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr= hiperlife::null);


hiperlife::SmartPtr<hiperlife::DOFsHandler> LoadDofHandler(const std::string& file,
                                                           hiperlife::ParamStructure& params,
                                                           std::vector<int>& mapNewToOld);

void UpdateDeformation(hiperlife::SmartPtr<hiperlife::DOFsHandler>& dof, const std::string& file,
                       hiperlife::ParamStructure& params, std::vector<int>& mapNewToOld);
