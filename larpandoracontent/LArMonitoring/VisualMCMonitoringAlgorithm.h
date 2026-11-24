/**
 *  @file   larpandoracontent/LArMonitoring/VisualMCMonitoringAlgorithm.h
 *
 *  @brief  Header file for the particle visualisation algorithm.
 *
 *  $Log: $
 */
#ifndef LAR_MC_MONITORING_ALGORITHM_H
#define LAR_MC_MONITORING_ALGORITHM_H 1

#include "Pandora/Algorithm.h"

namespace lar_content
{

/**
 *  @brief  VisualMCMonitoringAlgorithm class
 */
class VisualMCMonitoringAlgorithm : public pandora::Algorithm
{
public:
    /**
     *  @brief  Default constructor
     */
    VisualMCMonitoringAlgorithm();

    virtual ~VisualMCMonitoringAlgorithm();

private:
    typedef std::unordered_map<const pandora::MCParticle *, pandora::CaloHitList> MCHitsMap;

    pandora::StatusCode Run();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

#ifdef MONITORING
    /**
     * @brief Visualize the hits of each MCParticle.
     *        Hit groups are denoted with PDG descriptions and can be coloured by process.
     *
     * @return whether the MCParticle->hit map could be formed and visualized
     */
    pandora::StatusCode BuildMCHitMap();
#endif // MONITORING
   
    std::string m_caloHitListName;  ///< Name of the CaloHit list to be used
    std::string m_mcListName;       ///< Name of the MC particle list to be used
    bool m_colourByProcess;         ///< Flag to indicate whether to colour hits by process
    MCHitsMap m_mcHitsMap;          ///< Map of MC particles to their associated hits
};

} // namespace lar_content

#endif // LAR_MC_MONITORING_ALGORITHM_H
