<template>
  <section id="visualization-container">
    <div class="page-content">
      <!---Homepage-->
      <div v-if="!projectPage">      
        <div
          class="text-container"
          :class="{ mobile: mobileView}"
        >
          <div :class="{ typewriter: !mobileView}">
            <h1 class="title">
              {{ pageText.pageTitle }}
            </h1>
          </div>
          <h2 class="subtitle">
            {{ pageText.pageSubTitle }}
          </h2>
        </div>
        <ChartGrid :view="currentView" />
        <!---About the chart gallery project-->
        <VizSection
          :figures="false"
          :fig-caption="false"
        >
          <template #heading>
            <hr>
            <h2>
              {{ pageText.collaborationHeading }}
            </h2>
          </template>
          <template #aboveExplanation>
            <p
              v-if="pageText.collaborationDescription"
              v-html="pageText.collaborationDescription"
            />
          </template>
        </VizSection>
        <!---About Vizlab-->
        <VizSection
          :figures="true"
          :fig-caption="false"
        >
          <template #heading>
            <h3 v-if="pageText.teamData">
              {{ pageText.teamHeading }}
            </h3>
          </template>
          <template #aboveExplanation>
            <p
              v-if="pageText.teamData && pageText.teamText"
              v-html="pageText.teamText"
            />
          </template>
          <template #figures>
            <AboutTheTeam
              v-if="pageText.teamData"
              :data="pageText.teamData"
            />
          </template>
        </VizSection>
        <!---Highlighted Projects-->
        <VizSection
          :figures="false"
          :fig-caption="false"
        >
          <template #heading>
            <h3>
              {{ pageText.projectsHeading }}
            </h3>
          </template>
          <template #aboveExplanation>
            <p>
              {{ pageText.projectsLeadIn }}
              <span
                v-for="singleProjectKey in projectKeys"
                :key="singleProjectKey"
              >
                <RouterLink
                  :key="singleProjectKey"
                  :to="{ path: `/${text.projects[singleProjectKey].title.replace(/\s+/g, '-').toLowerCase()}` }"
                > {{ text.projects[singleProjectKey].title }}</RouterLink>
                <span v-if="projectKeys.indexOf(singleProjectKey) != projectKeys.length - 1 && projectKeys.length > 2">, </span>
                <span v-if="projectKeys.indexOf(singleProjectKey) == projectKeys.length - 2"> and </span>
              </span>
              projects.
            </p>
          </template>
        </VizSection>
      </div>
      <!---Project page-->
      <div v-if="projectPage">
        <VizSection
          :figures="true"
          :fig-caption="false"
        >
          <template #aboveExplanation>
            <h2 class="subtitle">
              The {{ pageText.fullTitle }} project
            </h2>
            <p
              v-if="pageText.pageHasSubtitle"
              class="project-subtitle"
              v-html="pageText.pageSubtitle"
            />
          </template>
          <template
            v-if="pageText.logo"
            #figures
          >
            <figure id="logo-container">
              <img
                :src="getImageURL(pageText.logo)"
                alt="Logo for InFindex project"
                class="logo"
              >
            </figure>
          </template>
          <template #belowExplanation>
            <h3>About the {{ pageText.fullTitle }} research</h3>
            <p
              v-for="paragraph, item in pageText.motivation"
              :key="item"
              v-html="paragraph"
            />
          </template>
        </VizSection>
        <VizSection
          :figures="true"
          :fig-caption="false"
        >
          <template #heading>
            <h3>{{ pageText.fullTitle }} visualizations</h3>
          </template>
          <template #figures>
            <ChartGrid :view="currentView" />
          </template>
        </VizSection>
        <VizSection
          :figures="true"
          :fig-caption="false"
        >
          <template #heading>
            <h3 v-if="pageText.teamData">
              Meet the team
            </h3>
          </template>
          <template #aboveExplanation>              
            <p
              v-if="pageText.teamData && pageText.teamText"
              v-html="pageText.teamText"
            />
          </template>
          <template #figures>
            <AboutTheTeam
              v-if="pageText.teamData"
              :key="projectRoute"
              :data="pageText.teamData"
            />
          </template>
        </VizSection>
      </div>
      <ReferencesSection
        v-if="projectReferences"
        title="Project resources"
        title-level="3"
        :references="projectReferences"
      />
    </div>
    <PreFooterCodeLinks :git-hub-repository-link="gitHubRepositoryLink" />
  </section>
</template>

<script setup>
  import { useRoute } from 'vue-router';
  import { computed, ref, watch } from 'vue';
  import { isMobile } from 'mobile-device-detect';
  import text from "@/assets/text/text.js";
  import ChartGrid from '@/components/ChartGrid.vue';
  import VizSection from '@/components/VizSection.vue';
  import AboutTheTeam from '@/components/AboutTheTeam.vue';
  import ReferencesSection from '@/components/ReferencesSection.vue';
  import references from "@/assets/text/references";
  import PreFooterCodeLinks from "@/components/PreFooterCodeLinks.vue";

  // global variables
  const route = useRoute()
  const mobileView = isMobile;
  const projectRoute = ref(route.params.projectRoute)
  const projectKey = ref(projectRoute.value ? `${projectRoute.value.replace(/-/g, '')}` : null)
  const projectKeys = Object.keys(text.projects)
    .filter(key => text.projects[key].enabled !== false)
    .sort(); // Get alphabetical list of project keys
  const currentView = computed(() => {
    return projectRoute.value ? projectRoute.value : 'all'
  });
  const projectPage = computed(() => {
    return projectRoute.value ? true : false
  });
  const pageText = computed(() => {
    return projectRoute.value ? text.projects[projectKey.value] : text.landingPage
  });
  const projectReferences = computed(() => {
    return projectRoute.value ? references[projectKey.value] : null
  })
  const gitHubRepositoryLink = import.meta.env.VITE_APP_GITHUB_REPOSITORY_LINK;

  //watches router params for changes
  watch(route, () => {
    projectRoute.value = route.params.projectRoute
    projectKey.value = projectRoute.value ? `${projectRoute.value.replace(/-/g, '')}` : null
  })

  function getImageURL(file) {
    return new URL(`../assets/images/${file}`, import.meta.url).href
  }

</script>

<style scoped>
  /* https://css-tricks.com/snippets/css/typewriter-effect/ */
  .typewriter h1 {
    overflow: hidden; /* Ensures the content is not revealed until the animation */
    border-right: .15em solid var(--usgs-blue); /* The typwriter cursor */
    white-space: nowrap; /* Keeps the content on a single line */
    margin: 0 auto; /* Gives that scrolling effect as the typing happens */
    animation: 
      typing 3.5s steps(40, end),
      blink-caret .9s step-end infinite;
  }

  /* The typing effect */
  @keyframes typing {
    from { width: 0 }
    to { width: 100% }
  }

  /* The typewriter cursor effect */
  @keyframes blink-caret {
    from, to { border-color: transparent }
    50% { border-color: var(--usgs-blue); }
  }

  #logo-container {
    text-align: center;
    margin-bottom: 0rem;
  }
  .logo {
    max-width: 150px;
    margin-top: 20px;
  }
</style>